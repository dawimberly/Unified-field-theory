"""PHY-135 (PRELIMINARY): apply the derived point-mass excess X (not N^p by hand) to the PHY-134 floors/ceilings.
Reuses PHY-134 definitions (physics/cq_mesoscopic.py up to the data block). Run from docs/chatgpt/."""
import numpy as np, json, sys
src = open('physics/cq_mesoscopic.py').read().split('out = {}')[0]; exec(src)
from scipy.optimize import brentq
def K(r, l): return (4*np.pi*l**2)**-1.5*np.exp(-r**2/(4*l**2))
def Nof(name): return (Mp/(23*DA)) if name == 'Pedalino' else H[name][0]/(H[name][4]*DA)
def evaluate(l, eta):
    floors, ceils, empty = {}, {'LVK': LVK}, []
    Np = Nof('Pedalino'); dIs = dI(l, Mp, Rp, sp); dIinc = eta*Mp**2/Np*(K(0, l)-K(sp, l))
    floors['Pedalino'] = KP*tp*(dIs+dIinc)/c**3
    X = {'Pedalino': (dIs+dIinc)/dIs}
    for nm in H:
        M, R = H[nm][0], H[nm][1]; N = Nof(nm)
        ir = invr(R, l) + eta/(N*np.sqrt(np.pi)*l); j2 = J2(R, l) + eta/(16*np.pi**1.5*N*l**5)
        X[nm] = dict(invr=ir/invr(R, l), J2=j2/J2(R, l))
        A, B = M*c**3*ir/(48*np.pi), hbar**2*(KP/c**3)*M*j2/2; Em = H[nm][2]
        disc = Em**2-4*A*B
        if disc < 0: empty.append(nm); continue
        r = np.sqrt(disc); floors[nm] = 2*B/(Em+r); ceils[nm] = (Em+r)/(2*A)
    fb = max(floors, key=floors.get); cb = min(ceils, key=ceils.get)
    return dict(l=l, X=X, floors=floors, floor=floors[fb], fbind=fb, ceil=ceils[cb], cbind=cb, empty=empty,
                allowed=bool(not empty and floors[fb] <= ceils[cb]), margin=float(np.log10(ceils[cb]/floors[fb])))
lstar = brentq(lambda l: np.log10(LVK/(KP*tp*dI(l, Mp, Rp, sp)/c**3)), 2e-9, 1e-7, xtol=1e-13)
ls = [l for l in np.logspace(-15, -3, 49) if l > lstar*1.0001]
out = {'lstar_nm': lstar*1e9, 'N': {nm: Nof(nm) for nm in ['Pedalino', *H]},
       'a_nm': {nm: 1e9*((4/3*np.pi*H[nm][1]**3)/Nof(nm))**(1/3) for nm in H}}
for eta in (0.0, 0.03, 1.0):
    sc = [evaluate(l, eta) for l in ls]
    al = [r['l'] for r in sc if r['allowed']]
    out[f'eta={eta}'] = dict(n_above=len(sc), n_allowed=len(al), allowed_range=(min(al), max(al)) if al else None,
                             min_margin=min((r['margin'], r['l'], r['fbind']) for r in sc), scan=sc)
    print(f"eta={eta}: allowed {len(al)}/{len(sc)} range {out[f'eta={eta}']['allowed_range']}  min margin {out[f'eta={eta}']['min_margin']}")
    for r in sc[::4]:
        print(f"   l={r['l']:.2e} floor {r['floor']:.2e} ({r['fbind']}) ceil {r['ceil']:.2e} ({r['cbind']}) margin {r['margin']:.2f}  X_ped {r['X']['Pedalino']:.4f} X_J2(LPF) {r['X']['LPF']['J2']:.3g} X_J2(Hofer) {r['X']['Hofer2023']['J2']:.3g}")
print('N', {k: f"{v:.2e}" for k, v in out['N'].items()}, 'a_nm', {k: round(v, 3) for k, v in out['a_nm'].items()})
json.dump(out, open(sys.argv[1], 'w'), indent=1, default=float)
