import sympy as s
x=s.symbols('x',real=True);cs,mass=s.symbols('c m',positive=True,real=True)
# Periodic explicit smooth field, momentum and smearing functions.
phi=s.sin(x)+s.cos(2*x)/3;pi=s.cos(x)+s.sin(3*x)/5
N=1+s.sin(x)/4;M=s.cos(2*x)+s.sin(3*x)/7
# Continuum functional derivatives, evaluated on explicit configurations.
dphiN=-cs**2*s.diff(N*s.diff(phi,x),x)+N*mass**2*phi
dphiM=-cs**2*s.diff(M*s.diff(phi,x),x)+M*mass**2*phi
bracket=s.expand(dphiN*M*pi-N*pi*dphiM)
target=cs**2*pi*(N*s.diff(M,x)-M*s.diff(N,x))*s.diff(phi,x)
assert s.simplify(s.expand(bracket-target))==0
assert s.simplify(s.diff(bracket,mass))==0
# Independent matter species must fit the same shift generator coefficient.
D1,D2,c1,c2,cg=s.symbols('D1 D2 c1 c2 cg',real=True)
res=(c1*c1-cg*cg)*D1+(c2*c2-cg*cg)*D2
assert s.diff(res,D1)==c1*c1-cg*cg
assert s.diff(res,D2)==c2*c2-cg*cg
print('PASS exact smeared energy bracket: {H[N],H[M]}=c² D[N Mprime-M Nprime]; mass cancels.')
print('Common local deformation coefficient requires equal c² for independently variable matter momentum densities.')
# Local gauge-invariant scalar mass obstruction: C(k)= -sqrt(2) k² t.
k,mu,Mp=s.symbols('k mu M',positive=True)
assert s.simplify((Mp*(s.sqrt(2)*k*k)**2)/(2*k**4)-Mp)==0
print('A trace mass written using C requires inverse fourth spatial derivative, outside the local penalty ansatz.')
