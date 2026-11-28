import numpy as np
import sympy as s
# Reduced three-mode Gaussian candidate: two TT modes and one transverse trace.
U=1.;kap=1.
for penalty in [0.,1.,10.,100.,1e4]:
 coeff=np.sqrt(U*(kap+2*penalty))
 ks=np.array([.001,.002,.004,.008])
 ws=coeff*ks**2
 assert abs(np.polyfit(np.log(ks),np.log(ws),1)[0]-2)<1e-12
 assert ws[0]>0 and ws[0]<.02
 # For normalized transverse trace t: C=-sqrt(2) k² t.
 for k,w in zip(ks,ws):
  vart=U/(2*w);varC=2*k**4*vart
  assert np.isclose(varC,U*k*k/coeff)
 print('penalty, trace frequency at k=.001, <t²>, <C²>:',penalty,ws[0],U/(2*ws[0]),U*.001**2/coeff)
# Finite volume can hide scalar, but required penalty grows as L^4.
cut=1.;required=[]
for L in [20.,40.,80.,160.]:
 kmin=2*np.pi/L;M=(cut**2/(U*kmin**4)-kap)/2
 required.append(M)
 assert np.isclose(U*(kap+2*M)*kmin**4,cut**2)
print('Finite-volume required M:',required)
assert np.isclose((required[3]+.5)/(required[2]+.5),16.)
# Hamiltonian flow at C=0 need not preserve C for positive E:E kinetics.
k=np.array([0.,0.,.3]);P=np.eye(3)-np.outer(k,k)/(k@k)
h=np.zeros((3,3));E=P
C=lambda a:k@a@k-(k@k)*np.trace(a)
assert C(h)==0 and abs(C(E)+2*(k@k))<1e-14
for M in [1.,100.,1e6]:
 # Penalty affects Edot, but not hdot at this initial condition.
 hdot=E
 assert abs(C(hdot))>.1
print('PASS: finite penalty leaves scalar oscillator and does not preserve C=0 as a constraint surface.')
# Dynamic matter Ward identity, free Klein-Gordon traveling wave.
x,t,m,p=s.symbols('x t m p',real=True,positive=True);w=s.sqrt(p*p+m*m)
phi=s.cos(p*x-w*t);pi=s.diff(phi,t);dx=s.diff(phi,x)
momentum=-pi*dx;stress=(pi*pi+dx*dx-m*m*phi*phi)/2
spatial=s.simplify(s.diff(stress,x));temporal=s.simplify(s.diff(momentum,t))
assert s.simplify(spatial+temporal)==0
for mass,kv,xx,tt in [(1.,1.,.2,.1),(.3,2.,.1,.2),(2.,.7,.4,.1)]:
 v=float(spatial.subs({m:mass,p:kv,x:xx,t:tt}))
 assert abs(v)>1e-3
 print('Matter spatial stress divergence:',v)
print('PASS: exact matter stress conservation requires momentum flow; spatial h_ij coupling alone is not gauge invariant for this matter.')
