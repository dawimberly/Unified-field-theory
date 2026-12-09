"""PHY-135 (PRELIMINARY): point-mass lattice vs smooth sphere for the CQ decoherence/diffusion functionals.
Units: constituent mass m=1, lattice spacing a=1. Kernel K_l FT = exp(-k^2 l^2) (PHY-130 v3 convention).
X = point-mass value / smooth uniform-sphere value (same M = N m, same volume N a^3)."""
import numpy as np, json, sys
from scipy.integrate import quad
from scipy.special import erf
rng = np.random.default_rng(1)

def F(x):
    x = np.asarray(x, float); out = np.ones_like(x); m = x > 1e-4
    out[m] = 3*(np.sin(x[m]) - x[m]*np.cos(x[m]))/x[m]**3; return out

def smooth(R, l, s):
    k = np.linspace(0, min(60/l, 4000/R) , 400001)[1:]; dk = k[1]-k[0]
    w = F(k*R)**2*np.exp(-(k*l)**2)
    I0 = np.sum(w*k**2)*dk/(2*np.pi**2)
    Is = np.sum(w*k**2*np.sinc(k*s/np.pi))*dk/(2*np.pi**2)
    invr = 2/np.pi*np.sum(w)*dk
    J2 = np.sum(w*k**4)*dk/(6*np.pi**2)
    return dict(dec=I0-Is, invr=invr, J2=J2)

def points(Ra, kind):
    if kind == 'lattice':
        n = int(np.ceil(Ra))+1; g = np.arange(-n, n+1)
        P = np.array(np.meshgrid(g, g, g, indexing='ij')).reshape(3, -1).T.astype(float)
        P = P[np.sum(P**2, 1) <= Ra**2]
    else:  # Poisson gas (complete disorder, eta=1), same mean density 1/a^3
        N = int(round(4/3*np.pi*Ra**3)); u = rng.normal(size=(N, 3)); u /= np.linalg.norm(u, axis=1)[:, None]
        P = u*Ra*rng.random(N)[:, None]**(1/3)
    return P

def pointsums(P, l, s):
    N = len(P); dec = 0.; invr = 0.; J2 = 0.; sv = np.array([s, 0, 0])
    c = (4*np.pi*l**2)**-1.5
    for i0 in range(0, N, 600):
        d = P[i0:i0+600, None, :] - P[None, :, :]
        r2 = np.sum(d**2, -1); r = np.sqrt(r2)
        K = c*np.exp(-r2/(4*l**2))
        Ks = c*np.exp(-np.sum((d+sv)**2, -1)/(4*l**2))
        dec += K.sum() - Ks.sum()
        with np.errstate(divide='ignore', invalid='ignore'):
            q = np.where(r > 0, erf(r/(2*l))/r, 1/(np.sqrt(np.pi)*l))
        invr += q.sum()
        J2 += (K*(1.5/l**2 - r2/(4*l**4))).sum()/3
    M2 = float(N)**2
    return dict(dec=dec/M2, invr=invr/M2, J2=J2/M2), N

rows = []
for kind in ('lattice', 'poisson'):
    for Ra in (4, 6, 8, 12):
        P = points(Ra, kind); N = len(P); R = (3*N/(4*np.pi))**(1/3)
        for l in (0.1, 0.3, 1.0, 3.0, 5*R):
            s = 3*R + 6*l
            pt, _ = pointsums(P, l, s); sm = smooth(R, l, s)
            X = {k: pt[k]/sm[k] for k in pt}
            # analytic predictions (DERIVED): incoherent self/diffuse term added to smooth
            eta = 1.0 if kind == 'poisson' else 0.0
            # incoherent (self / diffuse) term: eta=1 for l<<a (any body) or Poisson gas; lattice Bragg terms ignored (crossover l~0.3a has no prediction)
            e = 1.0 if (l < 0.2 or kind == 'poisson') else 0.0
            pred = dict(dec=1 + e*(1/(8*np.pi**1.5*l**3*N))/sm['dec'], invr=1 + e*(1/(np.sqrt(np.pi)*l*N))/sm['invr'],
                        J2=1 + e*(1/(16*np.pi**1.5*l**5*N))/sm['J2'])
            if l < 0.2: pred['dec'] -= 1; pred['J2'] -= 1   # l<<a: the smooth part is absent from dec/J2 (only self terms survive)
            if kind == 'lattice' and 0.2 < l < 0.5: pred = {k: float('nan') for k in pred}
            rows.append(dict(kind=kind, Ra=Ra, N=N, R=R, l=l, X=X, pred=pred))
            print(f"{kind:7s} N={N:5d} R={R:5.2f} l={l:6.2f}  X_dec={X['dec']:.4g} (pred {pred['dec']:.4g})  X_invr={X['invr']:.4g} (pred {pred['invr']:.4g})  X_J2={X['J2']:.4g} (pred {pred['J2']:.4g})", flush=True)

# p = dlnX/dlnN at fixed a, per (kind, l<R regimes)
fits = {}
for kind in ('lattice', 'poisson'):
    for l in (0.1, 0.3, 1.0, 3.0):
        sel = [r for r in rows if r['kind'] == kind and r['l'] == l]
        lnN = np.log([r['N'] for r in sel])
        for q in ('dec', 'invr', 'J2'):
            fits[f"{kind},l={l},{q}"] = float(np.polyfit(lnN, np.log([r['X'][q] for r in sel]), 1)[0])
    sel = [r for r in rows if r['kind'] == kind and r['l'] > 3]
    for q in ('dec', 'invr', 'J2'):
        fits[f"{kind},l=5R,{q}"] = float(np.polyfit(np.log([r['N'] for r in sel]), np.log([r['X'][q] for r in sel]), 1)[0])
for k, v in fits.items(): print(f"p fit {k}: {v:+.3f}")
json.dump(dict(rows=rows, p_fits=fits), open(sys.argv[1], 'w'), indent=1, default=float)
