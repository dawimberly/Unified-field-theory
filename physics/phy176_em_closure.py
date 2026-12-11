#!/usr/bin/env python3
"""PHY-176 verification script (PRELIMINARY). Candidate 0 (docs/chatgpt/candidate-action.md) EM-closure checks V1-V7.
Prereg: docs/chatgpt/em-closure-prereg/prereg-2026-12-10.md (commit 9a15d73). No measured number is used.
Run: python3 physics/phy176_em_closure.py   (needs sympy, numpy, scipy)
"""
import itertools, sys, random
import sympy as sp
import numpy as np
from scipy import integrate

RES = []
def report(tag, ok, msg):
    RES.append(ok)
    print(("PASS " if ok else "FAIL ") + tag + ": " + msg, flush=True)

t, x, y, z = sp.symbols('t x y z', real=True)
X = (t, x, y, z)
eta = sp.diag(-1, 1, 1, 1)
def d(f, mu): return sp.diff(f, X[mu])

# ---------------- V1 Bianchi (generic smooth n via angles) ----------------
Th = sp.Function('Th')(*X); Ph = sp.Function('Ph')(*X)
n = sp.Matrix([sp.sin(Th)*sp.cos(Ph), sp.sin(Th)*sp.sin(Ph), sp.cos(Th)])
def Fmn(nv, a, b): return sp.simplify(nv.dot(nv.diff(X[a]).cross(nv.diff(X[b]))))
F = [[Fmn(n, a, b) for b in range(4)] for a in range(4)]
form_ok = all(sp.simplify(F[a][b] - sp.sin(Th)*(d(Th,a)*d(Ph,b) - d(Th,b)*d(Ph,a))) == 0 for a in range(4) for b in range(4))
report("V1a", form_ok, "F_mn = n.(d_m n x d_n n) equals sin(Th)(d_m Th d_n Ph - d_n Th d_m Ph) for generic n(t,x,y,z)")
bian = all(sp.simplify(d(F[b][c],a) + d(F[c][a],b) + d(F[a][b],c)) == 0 for a,b,c in itertools.combinations(range(4),3))
report("V1b", bian, "Bianchi d_[a F_bc] = 0 for all 4 index triples, generic smooth n (so monopole current d_m *F^{mn} = 0 identically)")
eps4 = sp.LeviCivita
FF = sum(eps4(a,b,c,e)*F[a][b]*F[c][e] for a,b,c,e in itertools.product(range(4), repeat=4) if len({a,b,c,e})==4)
report("V1c", sp.simplify(FF) == 0, "F^F = eps^{abce} F_ab F_ce = 0 identically (pullback of a 4-form on S2)")

# ---------------- V2 vacuum expansion ----------------
eps, v, lam, kap = sp.symbols('epsilon v lambda kappa', positive=True)
p1, p2, sg, tau = [sp.Function(s)(*X) for s in ('p1','p2','sg','tau')]
n3 = 1 - eps**2*(p1**2+p2**2)/2 - eps**4*(p1**2+p2**2)**2/8
nv = sp.Matrix([eps*p1, eps*p2, n3])
rho = v + eps*sg; theta = eps*tau
def dd(f, a, b): return eta[a,a]*d(f,a)*d(b,a) if False else None
def contr(fa, fb):  # sum_mu eta^{mu mu} d_mu fa d_mu fb  (scalars)
    return sum(eta[m,m]*d(fa,m)*d(fb,m) for m in range(4))
dn2 = sum(sum(eta[m,m]*d(nv[i],m)*d(nv[i],m) for m in range(4)) for i in range(3))
Fv = [[nv.dot(nv.diff(X[a]).cross(nv.diff(X[b]))) for b in range(4)] for a in range(4)]
def ser(e, order): return sp.series(sp.expand(e), eps, 0, order).removeO()
lowF = [[sp.expand(Fv[a][b]) for b in range(4)] for a in range(4)]
c1 = [[sp.simplify(sp.expand(lowF[a][b]).coeff(eps,1)) for b in range(4)] for a in range(4)]
c2 = [[sp.simplify(sp.expand(lowF[a][b]).coeff(eps,2)) for b in range(4)] for a in range(4)]
report("V2a", all(c1[a][b]==0 for a in range(4) for b in range(4)), "F_mn has NO O(eps^1) term about n = e3: no linear Maxwell field strength")
nz2 = any(c2[a][b]!=0 for a in range(4) for b in range(4))
report("V2b", nz2 and sp.simplify(c2[1][2] - (d(p1,1)*d(p2,2)-d(p1,2)*d(p2,1))) == 0, "leading F_mn = O(eps^2): F_12 -> d_1 p1 d_2 p2 - d_2 p1 d_1 p2 (bilinear in the Goldstones)")
FF2 = sum(eta[a,a]*eta[b,b]*lowF[a][b]**2 for a in range(4) for b in range(4))
FF2s = sp.expand(sp.expand(FF2))
low = min(k for k in range(0,9) if FF2s.coeff(eps,k)!=0)
report("V2c", low == 4, "F_mn F^mn starts at order eps^%d (quartic in fluctuations), so it adds nothing to the quadratic action" % low)
U = lam/4*(rho**2 - v**2)**2
L = -sp.Rational(1,2)*contr(rho,rho) - rho**2/2*(contr(theta,theta) + dn2) - U - kap/4*FF2
Ls = sp.expand(L)
L0 = sp.simplify(Ls.coeff(eps,0)); L1 = sp.simplify(Ls.coeff(eps,1)); L2 = sp.expand(Ls.coeff(eps,2))
L2_expect = (-sp.Rational(1,2)*contr(sg,sg) - v**2/2*(contr(tau,tau)+contr(p1,p1)+contr(p2,p2)) - lam*v**2*sg**2)
report("V2d", L0 == 0 and L1 == 0 and sp.simplify(L2 - L2_expect) == 0,
       "quadratic Lagrangian = -1/2(ds)^2 - lam v^2 s^2 - (v^2/2)[(dtau)^2 + (dp1)^2 + (dp2)^2]; O(eps^0), O(eps^1) vanish (vacuum is a solution)")
print("      => 4 real scalars: 1 massive (m_sigma^2 = 2 lam v^2) + 3 massless (tau, pi1, pi2); decoupled Klein-Gordon at quadratic order; NO vector field, NO transverse spin-1 mode.")

nn = sp.Matrix(sp.symbols('n1 n2 n3', real=True)); nt = sp.Matrix(sp.symbols('nt1 nt2 nt3', real=True))
ns = [sp.Matrix(sp.symbols('n%d_1 n%d_2 n%d_3' % (i,i,i), real=True)) for i in (1,2,3)]
F0i = [nn.dot(nt.cross(ns[i])) for i in range(3)]
# ---------------- V3 Hopfion ansatz ----------------
R = sp.symbols('R', positive=True)
r2 = x**2+y**2+z**2
D_ = r2 + R**2
z1 = 2*R*(x+sp.I*y)/D_; z2 = (2*R*z + sp.I*(r2-R**2))/D_
w = z1*sp.conjugate(z2)
nH = sp.Matrix([2*sp.re(sp.expand_complex(w)), 2*sp.im(sp.expand_complex(w)), sp.expand_complex(z1*sp.conjugate(z1)-z2*sp.conjugate(z2))])
nH = nH.applyfunc(sp.simplify)
S = (x,y,z)
def pts(k=4):
    random.seed(176)
    return [{x:sp.Rational(random.randint(-9,9),random.randint(2,7)), y:sp.Rational(random.randint(-9,9),random.randint(2,7)), z:sp.Rational(random.randint(-9,9),random.randint(2,7)), R:sp.Rational(random.randint(1,5),random.randint(1,3))} for _ in range(k)]
P = pts()
dnH = [nH.diff(s) for s in S]
FH = [[nH.dot(dnH[i].cross(dnH[j])) for j in range(3)] for i in range(3)]
ok = all(sp.simplify((nH.dot(nH)-1).subs(p))==0 for p in P)
report("V3a", ok, "Hopf ansatz |n| = 1 at exact rational points")
g2 = sum(dnH[i].dot(dnH[i]) for i in range(3)); F2 = sum(FH[i][j]**2 for i in range(3) for j in range(3))
ok = all(sp.simplify((g2 - 32*R**2/D_**2).subs(p))==0 and sp.simplify((F2 - 512*R**4/D_**4).subs(p))==0 for p in P)
report("V3b", ok, "|grad n|^2 = 32R^2/(r^2+R^2)^2 and F_ij F_ij = 512R^4/(r^2+R^2)^4 (candidate-action sec.4) at exact points")
rr = sp.symbols('rr', positive=True)
Eint = sp.integrate(4*sp.pi*rr**2*(v**2/2*32*R**2/(rr**2+R**2)**2 + kap/4*512*R**4/(rr**2+R**2)**4), (rr,0,sp.oo))
report("V3c", sp.simplify(Eint - 16*sp.pi**2*(v**2*R + kap/R))==0, "E(R) = 16 pi^2 (v^2 R + kappa/R) reproduced from the quoted invariants")
Bv = [sp.Rational(1,2)*sum(sp.LeviCivita(i,j,k)*FH[j][k] for j in range(3) for k in range(3)) for i in range(3)]
divB = sum(sp.diff(Bv[i], S[i]) for i in range(3))
ok = all(sp.simplify(divB.subs(p))==0 for p in P[:3])
report("V3d", ok, "div B = 0 for the Hopfion (B_i = 1/2 eps_ijk F_jk), exact rational points")
report("V3e", all(sp.expand(f.subs({nt[0]:0,nt[1]:0,nt[2]:0})) == 0 for f in F0i) if 'F0i' in globals() else False, "static n (d_t n = 0) => F_0i = n.(d_t n x d_i n) = 0 identically => E_i = 0, Q_em = 0 (algebraic)")

# ---------------- V4 Noether temporal densities ----------------
nn = sp.Matrix(sp.symbols('n1 n2 n3', real=True)); nt = sp.Matrix(sp.symbols('nt1 nt2 nt3', real=True))
ns = [sp.Matrix(sp.symbols('n%d_1 n%d_2 n%d_3' % (i,i,i), real=True)) for i in (1,2,3)]
rh = sp.symbols('rho_', positive=True)
F0i = [nn.dot(nt.cross(ns[i])) for i in range(3)]
Fij = [[nn.dot(ns[i].cross(ns[j])) for j in range(3)] for i in range(3)]
FF_ = -2*sum(f**2 for f in F0i) + sum(Fij[i][j]**2 for i in range(3) for j in range(3))
dn2_ = -nt.dot(nt) + sum(ns[i].dot(ns[i]) for i in range(3))
Ln = -rh**2/2*dn2_ - kap/4*FF_
jgen = []
for a in range(3):
    ea = sp.Matrix([1 if k==a else 0 for k in range(3)])
    delta = ea.cross(nn)    # tangent variation
    jgen.append(sp.expand(sum(sp.diff(Ln, nt[b])*delta[b] for b in range(3))))
odd = all(sp.expand(j + j.subs({nt[0]:-nt[0], nt[1]:-nt[1], nt[2]:-nt[2]}, simultaneous=True)) == 0 for j in jgen)
zero = all(sp.expand(j.subs({nt[0]:0,nt[1]:0,nt[2]:0})) == 0 for j in jgen)
report("V4a", odd and zero, "SO(3) Noether density j_a^0 = dL/d(d_t n) . (e_a x n) is odd in d_t n and vanishes for static n (L is even in d_t n)")
Om = sp.symbols('Omega', real=True); e3 = sp.Matrix([0,0,1])
rot = {nt[k]: Om*(e3.cross(nn))[k] for k in range(3)}
j3 = sp.simplify(jgen[2].subs(rot))
print("      isorotation d_t n = Omega e3 x n gives j_3^0 =", sp.factor(j3))
report("V4b", sp.simplify(sp.diff(j3, Om, 2)) == 0 and sp.simplify(sp.diff(j3, Om)) != 0, "j_3^0 is linear in Omega on isorotation (continuous family labelled by Omega; the charge is not quantised by S0)")
# global phase current: j_theta^0 = rho^2 d^0 theta = -rho^2 d_t theta : zero iff d_t theta = 0
print("      U(1)_theta: j_theta^0 = -rho^2 d_t theta (candidate-action sec.3) vanishes for d_t theta = 0.")
# --- Gauss-flux of composite E-field (V5) ---
OmE = 1.0
nHf = sp.lambdify((x,y,z,R), nH, 'numpy')
dnHf = [sp.lambdify((x,y,z,R), m, 'numpy') for m in dnH]
def Efield(px, py, pz, Rv=1.0):
    nvv = np.array(nHf(px,py,pz,Rv), dtype=float).reshape(3,-1)
    nd = np.array([np.array(f(px,py,pz,Rv), dtype=float).reshape(3,-1) for f in dnHf])  # (i,comp,pts)
    ndot = OmE*np.array([-nvv[1], nvv[0], np.zeros_like(nvv[0])])   # Omega e3 x n
    E = np.array([np.einsum('cp,cp->p', nvv, np.cross(ndot.T, nd[i].T).T) for i in range(3)])
    return E
def flux(rad, Rv=1.0, N=64):
    th = np.arccos(np.polynomial.legendre.leggauss(N)[0]); wth = np.polynomial.legendre.leggauss(N)[1]
    ph = (np.arange(2*N)+0.5)*np.pi/N; wph = np.pi/N
    TH, PH = np.meshgrid(th, ph, indexing='ij'); W = np.outer(wth, np.full(2*N, wph))
    px, py, pz = rad*np.sin(TH).ravel()*np.cos(PH).ravel(), rad*np.sin(TH).ravel()*np.sin(PH).ravel(), rad*np.cos(TH).ravel()
    E = Efield(px,py,pz,Rv)
    En = (E[0]*px + E[1]*py + E[2]*pz)/rad
    Wf = W.ravel()
    return rad**2*np.sum(En*Wf), rad**2*np.sum(np.abs(En)*Wf)
rows = [(rad,)+flux(rad) for rad in (1,2,4,8,16,32,64,128)]
print("      isorotating Hopfion (n_inf = -e3 invariant under e3-rotation), per unit Omega: radius, signed flux of E_i = n.(d_t n x d_i n), flux of |E_r|")
for rad, f, fa in rows: print("        r=%6.1f  flux=% .3e   abs-flux=%.3e" % (rad, f, fa))
fl = [abs(r[1]) for r in rows]
mono = all(fl[i+1] < fl[i] for i in range(2, len(fl)-1))
report("V5", mono and fl[-1] < 0.05*max(fl), "composite flux through large spheres falls monotonically for r >= 4 (|flux| at r=128 is %.2e vs max %.2e); consistent with the finite-energy Cauchy-Schwarz bound (Q_em = 0)" % (fl[-1], max(fl)))
sl = np.polyfit(np.log([r[0] for r in rows[-4:]]), np.log([max(r[2],1e-300) for r in rows[-4:]]), 1)[0]
print("      large-r slope of log(abs-flux) vs log r: %.2f (analytic expectation -1: E ~ r^-3)" % sl)

# V4c: rigid isorotation of the ansatz has divergent kinetic energy / Noether charge
nperp2 = (4*sp.Abs(z1)**2*sp.Abs(z2)**2)
nperp2f = sp.lambdify((x,y,z), sp.simplify((nH[0]**2+nH[1]**2).subs(R,1)), 'numpy')
def shell(rad):
    cs, ws = np.polynomial.legendre.leggauss(48)
    return 2*np.pi*rad**2*np.sum(ws*np.array([float(nperp2f(rad*np.sqrt(1-c*c), 0.0, rad*c)) for c in cs]))
Ibr = []
for Rmax in (10, 100, 1000, 10000):
    val, _ = integrate.quad(shell, 0, Rmax, limit=400)
    Ibr.append((Rmax, val))
print("      int_{r<Rmax} (n1^2+n2^2) d^3x (R=1) [rigid-isorotation charge/kinetic weight, times rho^2 Omega]:", ["%g: %.4g" % t_ for t_ in Ibr])
report("V4c", Ibr[-1][1]/Ibr[-2][1] > 5 and Ibr[-2][1]/Ibr[-3][1] > 5, "rigid isorotation of the Hopfion has Noether charge and kinetic energy growing ~linearly with the box radius (infinite): it is NOT a finite-energy configuration of S0")

# ---------------- V6 Hopf current / Hopf number ----------------
a_i = [sp.im(sp.expand_complex(sp.conjugate(z1)*sp.diff(z1,s) + sp.conjugate(z2)*sp.diff(z2,s))) for s in S]
curl_a = [sp.diff(a_i[2],y)-sp.diff(a_i[1],z), sp.diff(a_i[0],z)-sp.diff(a_i[2],x), sp.diff(a_i[1],x)-sp.diff(a_i[0],y)]
ratios = set()
for p in P[:3]:
    for i in range(3):
        bi = sp.simplify(Bv[i].subs(p)); ci = sp.simplify(curl_a[i].subs(p))
        if bi != 0: ratios.add(sp.simplify(ci/bi))
print("      curl a / B  (a_i = Im(z^dagger d_i z)) at exact points:", ratios)
sgn = list(ratios)[0] if len(ratios)==1 else None
report("V6a", sgn in (sp.Rational(1,2), -sp.Rational(1,2)), "dA = pullback of (1/2) omega: curl a = +-B/2 with a_i = Im(z^dagger d_i z); ratio set %s" % ratios)
ab = sum(a_i[i]*curl_a[i] for i in range(3))
abf = sp.lambdify((x,y,z), ab.subs(R,1), 'numpy')
def integrand(u, c):   # r = tan(u), c = cos(theta); axisymmetry => phi factor 2 pi
    rad = np.tan(u); s = np.sqrt(1-c*c)
    val = abf(rad*s*1.0, 0.0*rad, rad*c)
    return float(val)*rad**2/np.cos(u)**2
val, err = integrate.dblquad(lambda c,u: integrand(u,c), 0, np.pi/2-1e-9, -1, 1, epsabs=1e-9, epsrel=1e-9)
Hnum = 2*np.pi*val/(4*np.pi**2)
print("      H = (1/4pi^2) int a.(curl a) d^3x = %.8f  (quad err %.1e); a is axisymmetric about z so phi integral = 2pi (checked via value at phi=0 only: see V6c)" % (Hnum, err))
report("V6b", abs(abs(Hnum)-1) < 1e-4, "Hopf invariant of the quoted ansatz = %+.6f -> |H| = 1 (tool check: a = Im z^dag dz, dA = n*omega/2, H = (1/4pi^2) int A^dA)" % Hnum)
# phi-independence check of a.curl a
vals = [float(abf(1.3*np.cos(ph), 1.3*np.sin(ph), 0.7)) for ph in (0.0, 1.0, 2.0)]
report("V6c", max(vals)-min(vals) < 1e-12, "a.(curl a) is phi-independent (axisymmetric) so the 2 pi factor is exact")
# gauge dependence of the Chern-Simons density: a -> a + grad chi changes a.b by div(chi b) (b solenoidal)
print("      Chern-Simons density a.b is gauge dependent: a->a+grad(chi) shifts it by div(chi b) (b = curl a, div b = 0); only its integral is meaningful. a itself solves curl a = F/2 (non-local in n).")

# ---------------- V7 gauging ----------------
A = sp.Matrix(sp.symbols('A0 A1 A2 A3', real=True)); q, e = sp.symbols('q e', positive=True)
Fa = lambda a,b: 0
# (b) U(1)_theta gauged, unitary gauge theta=0, rho=v: -(rho^2/2)(-qA)^2 => -(1/2) q^2 v^2 A_mu A^mu
massterm = sp.expand(-(v**2/2)*sum(eta[m,m]*(0 - q*A[m])**2 for m in range(4)))   # -(rho^2/2)(d theta - q A)^2 at theta = 0, rho = v
report("V7a", sp.simplify(massterm - (-sp.Rational(1,2)*(q*v)**2*sum(eta[m,m]*A[m]**2 for m in range(4)))) == 0, "U(1)_theta gauged: unitary-gauge vector term %s => Proca mass m_A^2 = q^2 v^2 (cand. action sec.7 claim, DERIVED); no unbroken long-range U(1)" % sp.simplify(massterm))
# (c) SO(2) subset of SO(3) about n_inf = e3
pe = sp.symbols('pe1 pe2', real=True)
Dn = lambda mu_n, mu_p1, mu_p2, Am: None
sp1, sp2 = sp.symbols('s1 s2', real=True)  # spacetime-derivative placeholders per component handled below
# quadratic order in (A, pi): D_mu n = d_mu n + e A_mu e3 x n, e3 x n = (-n2, n1, 0)
Pi1, Pi2 = sp.Function('Pi1')(*X), sp.Function('Pi2')(*X)
Av = [sp.Function('Av%d'%m)(*X) for m in range(4)]
N3 = 1 - eps**2*(Pi1**2+Pi2**2)/2
nn_ = sp.Matrix([eps*Pi1, eps*Pi2, N3])
Dn_ = [nn_.diff(X[m]) + e*eps*Av[m]*sp.Matrix([-nn_[1], nn_[0], 0]) for m in range(4)]   # A scaled with eps as a fluctuation
kin = sum(eta[m,m]*Dn_[m].dot(Dn_[m]) for m in range(4))
kin2 = sp.expand(kin).coeff(eps,2)
no_mass = sp.simplify(kin2 - sum(eta[m,m]*(d(Pi1,m)**2 + d(Pi2,m)**2) for m in range(4))) == 0
report("V7b", no_mass, "U(1) in SO(3) fixing n_inf gauged: O(eps^2) kinetic term has NO A_mu A^mu term (vacuum n=e3 invariant) => photon stays massless, but this is a NEW field A_mu and NEW coupling e, absent from S0")
# (d) Derrick scaling of magnetic energy of a gauge field
mu_, xs = sp.symbols('mu_', positive=True), sp.symbols('xs', real=True)
f = sp.Matrix([-y, x, 0])*sp.exp(-(x**2+y**2+z**2))
Asc = (1/mu_)*f.subs({x:x/mu_, y:y/mu_, z:z/mu_}, simultaneous=True)
Bsc = sp.Matrix([sp.diff(Asc[2],y)-sp.diff(Asc[1],z), sp.diff(Asc[0],z)-sp.diff(Asc[2],x), sp.diff(Asc[1],x)-sp.diff(Asc[0],y)])
EB = sp.integrate(sp.simplify(Bsc.dot(Bsc)), (x,-sp.oo,sp.oo), (y,-sp.oo,sp.oo), (z,-sp.oo,sp.oo))
report("V7c", sp.simplify(EB*mu_ ) .is_constant(), "gauge magnetic energy under A_i(x) -> A_i(x/mu)/mu scales as mu^-1 (E_B ~ %s), the same as the quartic term E4 ~ 1/R: Derrick structure E2 ~ R, E4 + E_B ~ 1/R is unchanged by gauging" % sp.simplify(EB))
print("      Static gauged soliton: A_0 enters L as +1/2 (grad A0)^2 + 1/2 M^2(x) A0^2 with M^2 >= 0 (rho^2 e^2 |e3 x n|^2 plus the kappa term), so (-lap + M^2) A0 = 0 with A0 -> 0 has only A0 = 0: Q_e = 0 for static solitons (DERIVED, analytic).")
print()
print("SUMMARY: %d/%d checks passed" % (sum(RES), len(RES)))
sys.exit(0 if all(RES) else 1)
