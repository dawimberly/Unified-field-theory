#!/usr/bin/env python3
"""PHY-119 phase 2: axially symmetric Faddeev-Skyrme hopfions (l,m) and rigid-rotor
inertia tensors, then the pre-registered SU(2) glueball comparison.

Energy (Sutcliffe 2007 normalisation, arXiv:0705.1468 eq. 2.1):
  E = 1/(32 pi^2 sqrt2) * Int [ d_i n.d_i n + 1/2 (d_i n x d_j n)^2 ] d^3x
Ansatz: n = R_3(l*theta) phi(rho,z), phi unit vector on the (rho,z) half plane,
phi = e3 on the axis and at the outer boundary -> Q = l*m.
Discretisation: nodes rho_i = i h (axis fixed to e3). Quadratic gradient term on links, l^2/rho^2|w|^2 on nodes,
quartic terms on cells as the average of 4 corner stencils (unit vector + 2 adjacent edges). (Pure-cell and pure-central-difference schemes let the knot unwind through
lattice zero modes, so they were replaced; see the phase-2 note.)
Inertia (same overall normalisation, Lorentz-invariant kinetic terms):
  U33 = Int F(w), w = e3 x phi
  V11 = Int 1/2 [F(rho b - z a) + F((z l/rho) w)],
  F(v) = |v|^2 + |v x a|^2 + |v x b|^2 + (l/rho)^2 |v x w|^2,  a=d_rho phi, b=d_z phi.
Rotor (Amari et al. 2025, arXiv:2503.16810 eq. 4):
  E = M + J(J+1)/(2 V11) + (K3^2/2)(1/U33 - l^2/V11).
"""
import sys, json, time
import numpy as np
from scipy.optimize import minimize

NORM = 1.0 / (32 * np.pi**2 * np.sqrt(2))

def cross(a, b):
    return np.stack([a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]])

def dot(a, b):
    return (a*b).sum(0)

class Grid:
    def __init__(self, h, L, l):
        self.h, self.L, self.l = h, L, l
        self.Nr = int(round(L/h)); self.Nz = int(round(2*L/h))
        self.rn = np.arange(self.Nr+1)*h
        self.zn = -L + np.arange(self.Nz+1)*h
        # Mixed scheme (avoids the odd/even and hourglass zero modes that let knots unwind):
        #   quadratic gradient term on links, l^2/rho^2 |w|^2 on nodes, quartic terms on cells
        #   (bilinear cell average and cell-centred derivatives).
        rc = (np.arange(self.Nr)+0.5)*h; zc = -L + (np.arange(self.Nz)+0.5)*h
        self.rc, self.zc = np.meshgrid(rc, zc, indexing='ij')
        self.wt = 2*np.pi*self.rc*h*h*NORM            # cell volume x normalisation
        self.l2r2 = (l/self.rc)**2
        # links: rho-links at (i+1/2, j) for j=0..Nz ; z-links at (i, j+1/2)
        self.wr = 2*np.pi*(np.arange(self.Nr)+0.5)[:, None]*h*h*NORM*np.ones((1, self.Nz+1))
        self.wz = 2*np.pi*(np.arange(self.Nr+1)*h)[:, None]*h*h*NORM*np.ones((1, self.Nz))
        rn = np.arange(self.Nr+1)*h
        self.wn = 2*np.pi*rn[:, None]*h*h*NORM*np.ones((1, self.Nz+1))
        with np.errstate(divide='ignore'):
            self.kn = np.where(rn > 0, (l/np.where(rn > 0, rn, 1))**2, 0.0)[:, None]*np.ones((1, self.Nz+1))

    def full(self, u):
        # u: interior nodes (3, Nr-1, Nz-1) unnormalised; boundary (axis, outer) = e3
        P = np.zeros((3, self.Nr+1, self.Nz+1)); P[2] = 1.0
        nu = np.sqrt((u**2).sum(0))
        P[:, 1:self.Nr, 1:self.Nz] = u/nu
        return P, nu

    def cells(self, P):
        h = self.h
        A = P[:, :-1, :-1]; B = P[:, 1:, :-1]; C = P[:, :-1, 1:]; D = P[:, 1:, 1:]
        phi = 0.25*(A+B+C+D)
        a = (B+D-A-C)/(2*h)
        b = (C+D-A-B)/(2*h)
        return phi, a, b

    def scatter(self, gphi, ga, gb):
        h = self.h
        G = np.zeros((3, self.Nr+1, self.Nz+1))
        G[:, :-1, :-1] += 0.25*gphi - ga/(2*h) - gb/(2*h)
        G[:, 1:, :-1] += 0.25*gphi + ga/(2*h) - gb/(2*h)
        G[:, :-1, 1:] += 0.25*gphi - ga/(2*h) + gb/(2*h)
        G[:, 1:, 1:] += 0.25*gphi + ga/(2*h) + gb/(2*h)
        return G

    def energy(self, P, grad=True):
        h = self.h
        dr = (P[:, 1:, :] - P[:, :-1, :])/h; dz = (P[:, :, 1:] - P[:, :, :-1])/h
        e2 = (self.wr*dot(dr, dr)).sum() + (self.wz*dot(dz, dz)).sum() \
            + (self.wn*self.kn*(P[0]**2+P[1]**2)).sum()
        # quartic term: average over the 4 corners of each cell, each corner uses its own unit
        # vector and its two adjacent edges (no averaged, non-unit vectors -> no zero modes)
        k = self.l2r2; W = 0.25*self.wt
        A = P[:, :-1, :-1]; B = P[:, 1:, :-1]; C = P[:, :-1, 1:]; D = P[:, 1:, 1:]
        eAB = (B-A)/h; eCD = (D-C)/h; eAC = (C-A)/h; eBD = (D-B)/h
        corners = [(A, eAB, eAC, 0), (B, eAB, eBD, 1), (C, eCD, eAC, 2), (D, eCD, eBD, 3)]
        E4 = 0.0
        G = np.zeros((3, self.Nr+1, self.Nz+1))
        sl = [(slice(None, -1), slice(None, -1)), (slice(1, None), slice(None, -1)),
              (slice(None, -1), slice(1, None)), (slice(1, None), slice(1, None))]
        gAB = 0; gCD = 0; gAC = 0; gBD = 0
        for phi, a, b, c in corners:
            w = np.stack([-phi[1], phi[0], np.zeros_like(phi[0])])
            aa, bb, ab, ww = dot(a, a), dot(b, b), dot(a, b), dot(w, w)
            aw, bw = dot(a, w), dot(b, w)
            E4 = E4 + (W*((aa*bb - ab**2) + k*(aa*ww - aw**2 + bb*ww - bw**2))).sum()
            if grad:
                ga = W*(2*(bb*a - ab*b) + 2*k*(ww*a - aw*w))
                gb = W*(2*(aa*b - ab*a) + 2*k*(ww*b - bw*w))
                gw = W*(2*k*((aa*w - aw*a) + (bb*w - bw*b)))
                i, j = sl[c]
                G[0, i, j] += gw[1]; G[1, i, j] -= gw[0]
                if c in (0, 1): gAB = gAB + ga
                else: gCD = gCD + ga
                if c in (0, 2): gAC = gAC + gb
                else: gBD = gBD + gb
        if not grad:
            return e2+E4, e2, E4
        for g_, (p_, m_) in [(gAB, (1, 0)), (gCD, (3, 2)), (gAC, (2, 0)), (gBD, (3, 1))]:
            G[:, sl[p_][0], sl[p_][1]] += g_/h; G[:, sl[m_][0], sl[m_][1]] -= g_/h
        gr = 2*self.wr*dr/h; gz = 2*self.wz*dz/h
        G[:, 1:, :] += gr; G[:, :-1, :] -= gr
        G[:, :, 1:] += gz; G[:, :, :-1] -= gz
        G[0] += 2*self.wn*self.kn*P[0]; G[1] += 2*self.wn*self.kn*P[1]
        return e2+E4, G

    def fun(self, x):
        u = x.reshape(3, self.Nr-1, self.Nz-1)
        P, nu = self.full(u)
        E, G = self.energy(P)
        g = G[:, 1:self.Nr, 1:self.Nz]
        ph = u/nu
        g = (g - dot(g, ph)*ph)/nu
        return E, g.ravel()

    def degree(self, P):
        phi, a, b = self.cells(P)
        n = phi/np.sqrt(dot(phi, phi))
        return (dot(n, cross(a, b))*self.h*self.h).sum()/(4*np.pi)

    def inertia(self, P):
        h = self.h; k = self.l2r2
        A = P[:, :-1, :-1]; B = P[:, 1:, :-1]; C = P[:, :-1, 1:]; D = P[:, 1:, 1:]
        eAB = (B-A)/h; eCD = (D-C)/h; eAC = (C-A)/h; eBD = (D-B)/h
        U33 = V11 = 0.0
        for phi, a, b in [(A, eAB, eAC), (B, eAB, eBD), (C, eCD, eAC), (D, eCD, eBD)]:
            w = np.stack([-phi[1], phi[0], np.zeros_like(phi[0])])
            def F(v):
                return dot(v, v) + dot(cross(v, a), cross(v, a)) + dot(cross(v, b), cross(v, b)) \
                    + k*dot(cross(v, w), cross(v, w))
            U33 += 0.25*(self.wt*F(w)).sum()
            X = self.rc*b - self.zc*a
            Y = (self.zc*self.l/self.rc)*w
            V11 += 0.25*(self.wt*0.5*(F(X)+F(Y))).sum()
        return U33, V11

    def init(self, m, r0, R0):
        R, Z = np.meshgrid(self.rn[1:self.Nr], self.zn[1:self.Nz], indexing='ij')
        d = np.hypot(R-r0, Z); beta = np.arctan2(Z, R-r0)
        f = np.where(d < R0, np.pi*(1-d/R0), 0.0)
        return np.stack([np.sin(f)*np.cos(m*beta), np.sin(f)*np.sin(m*beta), np.cos(f)])

    def interp_from(self, other, Pother):
        # bilinear interpolation of a converged field from another grid (same L)
        from scipy.interpolate import RegularGridInterpolator
        R, Z = np.meshgrid(self.rn[1:self.Nr], self.zn[1:self.Nz], indexing='ij')
        out = []
        for c in range(3):
            f = RegularGridInterpolator((other.rn, other.zn), Pother[c])
            out.append(f(np.stack([R.ravel(), Z.ravel()], -1)).reshape(R.shape))
        u = np.stack(out); return u/np.sqrt(dot(u, u))

def relax(g, u0, maxiter, tag, log):
    t = time.time()
    res = minimize(g.fun, u0.ravel(), jac=True, method='L-BFGS-B',
                   options=dict(maxiter=maxiter, maxcor=20, gtol=1e-10, ftol=1e-15))
    u = res.x.reshape(u0.shape); P, _ = g.full(u)
    E, E2, E4 = g.energy(P, grad=False)
    U, V = g.inertia(P); deg = g.degree(P)
    rec = dict(tag=tag, h=g.h, L=g.L, l=g.l, E=E, E2=E2, E4=E4, virial=E2/E4, deg=deg,
               U33=U, V11=V, nit=res.nit, msg=str(res.message), secs=time.time()-t)
    log.write(json.dumps(rec)+'\n'); log.flush(); print(rec, flush=True)
    return P, rec

if __name__ == '__main__':
    stage = sys.argv[1]
    out = '/workspace/uft-work/runs/phy119/'
    knots = {'Q1_11': (1, 1, 1.6, 1.5), 'Q2_21': (2, 1, 2.0, 1.9), 'Q2_12': (1, 2, 2.4, 2.3)}  # (l, m, ring radius, disc radius<ring radius)
    L = 7.5
    if stage == 'gradcheck':
        g = Grid(0.5, 4.0, 2); u = g.init(1, 1.5, 1.6) + 0.05*np.random.default_rng(0).normal(size=(3, g.Nr-1, g.Nz-1))
        x = u.ravel(); E, gr = g.fun(x); rng = np.random.default_rng(1)
        for _ in range(5):
            i = rng.integers(x.size); e = np.zeros_like(x); e[i] = 1e-6
            print(gr[i], (g.fun(x+e)[0]-g.fun(x-e)[0])/2e-6)
        sys.exit()
    hs = {'coarse': [0.2], 'main': [0.2, 0.1], 'refine': [0.2, 0.1, 0.07]}[stage]
    log = open(out+f'phy119_{stage}.jsonl', 'a')
    for name, (l, m, r0, R0) in knots.items():
        prev = None
        for h in hs:
            g = Grid(h, L, l)
            u0 = g.init(m, r0, R0) if prev is None else g.interp_from(*prev)
            P, rec = relax(g, u0, 20000, name, log)
            np.save(out+f'{name}_h{h}.npy', P)
            prev = (g, P)
