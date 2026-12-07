#!/usr/bin/env python3
"""PHY-100: how close to pure J=1/2 is the Pi-odd (fermionic) ground state of the Q=1 hopfion with DMI (kappa=0.5), Zeeman M=1?
Steps: (1) inertia tensor from saved relaxed minimisers (rigid rotations: spatial Sx,Sy,Sz and isospin Iz generators);
(2) DMI pinning potential V(R) over spatial orientations R in SO(3) (rigid, unrelaxed; exact closed form V = kappa*NORM*sum_jl R_jl M_jl);
(3) rotor-in-potential spectrum on SU(2) in the Wigner-D basis, Pi-odd (half-odd J) and Pi-even (integer J).
Kinetic term (CITED form, Krusch-Speight hep-th/0503067 eq 5.1 with lambda=1; ASSUMED for our model): T = NORM*int[|n_t|^2 + sum_i |n_t x d_i n|^2];
inertia I = 2 T/omega^2.  hbar is NOT fixed by the model (hbar_t = hbar/(E_unit L_unit), c=1): scanned.
Labels in the note."""
import os, sys, math, json
import numpy as np
D = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, D)
RUNS = "/workspace/uft-work/runs"
NORM = 1 / (32 * math.sqrt(2) * math.pi ** 2)
GR = {"A": (51, 0.20), "B": (63, 0.16), "C": (77, 0.13)}
out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); out.append(s)

def load(grid, kap):
    N, h = GR[grid]; n = np.load(f"{RUNS}/base_{grid}_k{kap}.npy")
    d = lambda f, ax: (np.roll(f, -1, ax) - np.roll(f, 1, ax)) / (2 * h)
    dn = np.stack([np.stack([d(n[c], ax) for c in range(3)]) for ax in range(3)])   # dn[i, c, x, y, z]
    x = (np.arange(N) - (N - 1) / 2) * h; X, Y, Z = np.meshgrid(x, x, x, indexing="ij")
    return n, dn, (X, Y, Z), N, h

def cr(a, b): return np.stack([a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]])

def inertia(grid, kap):
    n, dn, (X, Y, Z), N, h = load(grid, kap)
    # generators of n'(x)=n(R^-1 x), R=exp(eps S_a):  G_a n = -(e_a x x).grad n ; isospin about e3: e3 x n
    ex = [np.array([1., 0, 0]), np.array([0, 1., 0]), np.array([0, 0, 1.])]
    pos = (X, Y, Z)
    G = []
    for a in range(3):
        v = np.array([ex[a][1]*pos[2] - ex[a][2]*pos[1], ex[a][2]*pos[0] - ex[a][0]*pos[2], ex[a][0]*pos[1] - ex[a][1]*pos[0]])   # e_a x x
        G.append(-sum(v[i] * dn[i] for i in range(3)))
    zh = np.zeros_like(n); zh[2] = 1.0; G.append(cr(zh, n))
    names = ["Sx", "Sy", "Sz", "Iz"]
    def B(u, v, lorentz=True):
        s = (u * v).sum()
        if lorentz: s += sum((cr(u, dn[i]) * cr(v, dn[i])).sum() for i in range(3))
        return 2 * NORM * h ** 3 * s       # I = 2*kinetic energy at unit angular velocity (Sutcliffe units)
    I4 = np.array([[B(G[a], G[b]) for b in range(4)] for a in range(4)])
    I4m = np.array([[B(G[a], G[b], False) for b in range(4)] for a in range(4)])   # PHY-87-style kinetic (mass density 1, no quartic)
    return names, I4, I4m

def Mtensor(grid, kap):
    n, dn, _, N, h = load(grid, kap)
    eps = np.zeros((3, 3, 3))
    for i, j, k in ((0,1,2),(1,2,0),(2,0,1)): eps[i,j,k] = 1; eps[i,k,j] = -1
    M = np.zeros((3, 3))
    for j in range(3):
        for l in range(3):
            M[j, l] = sum(eps[i, j, k] * (n[i] * dn[l, k]).sum() for i in range(3) for k in range(3)) * h ** 3
    return M

def Rz(b): c, s = math.cos(b), math.sin(b); return np.array([[c, -s, 0], [s, c, 0], [0, 0, 1.0]])
def Ry(b): c, s = math.cos(b), math.sin(b); return np.array([[c, 0, s], [0, 1.0, 0], [-s, 0, c]])
def Rx(b): c, s = math.cos(b), math.sin(b); return np.array([[1.0, 0, 0], [0, c, -s], [0, s, c]])

def wigner_d(J2, beta):
    """d^J_{m m'}(beta), J=J2/2; returns array [m index (2J+1), m' index] with m from -J..J."""
    J = J2 / 2; dim = J2 + 1; d = np.zeros((dim, dim, len(beta)))
    f = lambda x: math.factorial(int(round(x)))
    for a, m in enumerate(np.arange(-J, J + 1)):
        for b, mp in enumerate(np.arange(-J, J + 1)):
            pref = math.sqrt(f(J + m) * f(J - m) * f(J + mp) * f(J - mp))
            s = np.zeros(len(beta))
            for k in range(0, J2 + 1):
                A1, A2, A3 = J + m - k, k, mp - m + k   # standard formula: sum_k (-1)^(k-m+mp) / ((J+m-k)! k! (J-k-mp)! (k-m+mp)!) c^(2J-2k+m-mp) s^(2k-m+mp)
                A3 = J - k - mp; A4 = k - m + mp
                if A1 < -1e-9 or A3 < -1e-9 or A4 < -1e-9: continue
                s += ((-1) ** int(round(k - m + mp))) / (f(A1) * f(k) * f(A3) * f(A4)) * np.cos(beta / 2) ** (2 * J - 2 * k + m - mp) * np.sin(beta / 2) ** (2 * k - m + mp)
            d[a, b] = pref * s
    return d

def build(J2list, nq):
    xs, ws = np.polynomial.legendre.leggauss(nq); beta = np.arccos(xs)      # int sinb db = int dx
    basis = []; dat = {}
    for J2 in J2list:
        dat[J2] = wigner_d(J2, beta)
        for a in range(J2 + 1):
            for b in range(J2 + 1): basis.append((J2, a - J2 / 2 * 0, b))
    # store basis as (J2, m2, k2): m = (2a - J2)/2
    B = []
    for J2 in J2list:
        for a in range(J2 + 1):
            for b in range(J2 + 1): B.append((J2, 2 * a - J2, 2 * b - J2))
    return beta, ws, dat, B

def potential(Pm, J2list, nq):
    beta, ws, dat, B = build(J2list, nq)
    nb = len(B); V = np.zeros((nb, nb), dtype=complex)
    al = [0, 2 * math.pi / 3, 4 * math.pi / 3]
    # Fourier components c_{mu nu}(beta) of f(R)= sum_jl Pm_jl R_jl(alpha, beta, gamma), R=Rz(a)Ry(b)Rz(g)
    cmn = {}
    for mu in (-1, 0, 1):
        for nu in (-1, 0, 1):
            c = np.zeros(len(beta), dtype=complex)
            for ia, a in enumerate(al):
                for ig, g in enumerate(al):
                    ph = np.exp(-1j * (mu * a + nu * g)) / 9
                    for q, bq in enumerate(beta):
                        R = Rz(a) @ Ry(bq) @ Rz(g)
                        c[q] += ph * (Pm * R).sum()
            cmn[(mu, nu)] = c
    # <a|V|b> = sqrt((2Ja+1)(2Jb+1))/2 * int dx d_a d_b c_{mu nu},  mu = m_b - m_a, nu = k_b - k_a
    # build d-matrix stack
    idx = {}; Dst = np.zeros((nb, len(beta)))
    for i, (J2, m2, k2) in enumerate(B):
        Dst[i] = dat[J2][(m2 + J2) // 2, (k2 + J2) // 2]
    Jv = np.array([b[0] for b in B]); mv = np.array([b[1] for b in B]); kv = np.array([b[2] for b in B])
    sq = np.sqrt((Jv + 1.0))   # sqrt(2J+1) = sqrt(J2+1)
    for (mu, nu), c in cmn.items():
        mask = ((mv[None, :] - mv[:, None]) == 2 * mu) & ((kv[None, :] - kv[:, None]) == 2 * nu)
        W = (Dst * (ws * c)[None, :]) @ Dst.T
        V += np.where(mask, W, 0) * (sq[:, None] * sq[None, :]) / 2
    return B, V

def spectrum(a, b, kappaNP, hbar, J2list, nq, Pm=None):
    B, V = potential(kappaNP, J2list, nq)
    Jv = np.array([x[0] / 2 for x in B]); kv = np.array([x[2] / 2 for x in B])
    H0 = hbar ** 2 * ((Jv * (Jv + 1) - kv ** 2) / (2 * a) + kv ** 2 / (2 * b))
    return B, H0, V

def solve(B, H0, V, parity):
    sel = np.array([(x[0] % 2 == (1 if parity == "odd" else 0)) for x in B])
    H = np.diag(H0)[np.ix_(sel, sel)] + V[np.ix_(sel, sel)]
    w, U = np.linalg.eigh(H); Bs = [x for x, s in zip(B, sel) if s]
    return w, U, Bs

if __name__ == "__main__":
    kap = 0.5
    res = {}
    for grid in ("A", "C"):
        names, I4, I4m = inertia(grid, kap)
        names0, I40, I4m0 = inertia(grid, 0.0) if grid == "A" else (None, None, None)
        Mt = Mtensor(grid, kap)
        P(f"== grid {grid}, kappa={kap}")
        P("inertia tensor, Lorentz-invariant kinetic term (KS 5.1), Sutcliffe units (E_unit * L_unit^2 with c = 1), rows/cols Sx Sy Sz Iz:")
        P(np.array2string(I4, precision=3, suppress_small=True))
        P("mixed Sz+Iz generator (should annihilate the knot): T-norm^2 of (Sz+Iz) =", f"{I4[2,2]+I4[3,3]+2*I4[2,3]:.4g}", " vs Sz,Sz", f"{I4[2,2]:.4g}", " -> relative", f"{(I4[2,2]+I4[3,3]+2*I4[2,3])/I4[2,2]:.3f}")
        P("PHY-87-style kinetic (mass density 1, no quartic), same indexing:"); P(np.array2string(I4m, precision=3, suppress_small=True))
        a = 0.5 * (I4[0, 0] + I4[1, 1]); b = I4[2, 2]
        P(f"  a = (Ixx+Iyy)/2 = {a:.4f}, b = Izz = {b:.4f}, Ixx/Iyy = {I4[0,0]/I4[1,1]:.4f}, max|offdiag among xyz|/a = {np.abs(I4[:3,:3]-np.diag(np.diag(I4[:3,:3]))).max()/a:.2e}")
        if I40 is not None:
            P(f"  kappa=0 control: Ixx={I40[0,0]:.4f} Iyy={I40[1,1]:.4f} Izz={I40[2,2]:.4f} (Iz,Iz)={I40[3,3]:.4f}  (KS Table 2, lambda=1, rational-map ansatz: a*=418.8, b*=369.7 in unnormalised integral units; ours x 1/(2 NORM) = Ixx/(2NORM) = {I40[0,0]/(2*NORM):.1f}, Izz: {I40[2,2]/(2*NORM):.1f})")
        P("DMI tensor M_jl = eps_ijk int n_i d_l n_k (unnormalised):"); P(np.array2string(Mt, precision=3, suppress_small=True))
        Pm = kap * NORM * Mt
        P(f"  V(R) = kappa*NORM*sum_jl R_jl M_jl; check R=1: {np.trace(Pm*0+Pm):.5f} (trace-weighted V); expected E_DMI = -0.0964 (A)")
        for lab, R in (("Rx(+90)", Rx(math.pi/2)), ("Rx(-90)", Rx(-math.pi/2)), ("Rx(180)", Rx(math.pi))):
            P(f"  V({lab}) - V(1) = {(Pm*(R-np.eye(3))).sum():+.5f}   (lattice rot90 tilt energy: +0.05046 (A) / +0.05657 (C) at 90 deg, +0.10093 / +0.11313 at 180 deg)")
        P(f"  V(Rz(b)) - V(1) at b=180: {(Pm*(Rz(math.pi)-np.eye(3))).sum():+.5f}  (PHY-87 rigid barrier 2A = 0.1839 (A) for the internal phase slip)")
        res[grid] = (a, b, Pm, I4, I4m, Mt)
    json.dump({g: dict(a=v[0], b=v[1], Pm=v[2].tolist(), I4=v[3].tolist(), I4m=v[4].tolist()) for g, v in res.items()}, open(os.path.join(D, "rotor_spectrum_inputs.json"), "w"))
    open(os.path.join(D, "rotor_spectrum_inertia_results.txt"), "w").write("\n".join(out) + "\n")
