"""DERIVED: connected degree-preserving cycle backbone with coherent dressing.
ASSUMED: unit parameters; fixed Gaussian vacuum of each chosen backbone.
Numerical values illustrate the analytic theorem, not its proof.
"""
from fractions import Fraction as R
from math import sqrt
import numpy as np


def backbone(F):
    n=12*F;A=np.zeros((n,n),dtype=np.int64)
    for a in range(F):
        for i in range(6):
            for j in range(6):
                if i==j==0:continue
                u=12*a+i;v=12*a+6+j;A[u,v]=A[v,u]=1
        u=12*a;v=12*((a+1)%F)+6;A[u,v]=A[v,u]=1
    return A


def bloch(F):
    ks=2*np.pi*np.arange(F)/F
    out=[]
    for k in ks:
        t=np.sqrt(324-100*np.sin(k/2)**2)
        plus=np.sqrt(18+t);minus=np.sqrt(max(0.,18-t))
        out.extend([0.]*8+[plus,-plus,minus,-minus])
    return np.sort(out)

for F in (2,3,4,8):
    A=backbone(F);n=len(A)
    assert np.array_equal(A.sum(1),np.full(n,6))
    assert np.trace(A@A@A)==0
    visited={0};todo=[0]
    while todo:
        i=todo.pop()
        for j in np.flatnonzero(A[i]):
            if int(j) not in visited:visited.add(int(j));todo.append(int(j))
    assert len(visited)==n
    assert np.allclose(np.linalg.eigvalsh(A),bloch(F),atol=1e-7)
    D=216*n-int(np.trace(np.linalg.matrix_power(A,4)))
    assert D==200*F
    # Independently verify the exact local integer-deficit argument on this family.
    C=A@A
    deficits=216-np.diag(C@C)
    assert set(deficits)=={10,50}
print('Degree, triangle, connectivity, full/Bloch spectrum, and moment checks passed')

# Independent finite-N spring trace and triangle expectation checks.
A=backbone(2);n=len(A);p=R(1,100);D=n-7;alpha=D*p
lap=6*np.eye(n)-A
w,V=np.linalg.eigh(np.eye(n)+lap)
C=(V*(1/np.sqrt(w)))@V.T
Lmissing=(n-7)*np.eye(n)-(np.ones((n,n))-np.eye(n)-A)
direct_spring=float(p)*np.trace(Lmissing@C)/(4*n)
smean=np.trace(C)/n;tmean=np.trace(lap@C)/n
formula_spring=float(p)/4*(n*smean-1-tmean)
assert abs(direct_spring-formula_spring)<1e-12
tri=R(0)
for i in range(n):
    for j in range(i+1,n):
        for k in range(j+1,n):
            tri+=(R(1) if A[i,j] else p)*(R(1) if A[i,k] else p)*(R(1) if A[j,k] else p)
tri_formula=n*(15*p+3*(n-12)*p*p+(R((n-1)*(n-2),6)-15-3*(n-12))*p**3)
assert tri==tri_formula
print('Independent finite-N scalar trace and exact triangle expectations passed')

sf=(1+10/sqrt(7)+1/sqrt(13))/12
ef=(1+10*sqrt(7)+sqrt(13))/24

def optimum(s):
    a=1+s/4;lo=0.;hi=1.
    for _ in range(100):
        y=(lo+hi)/2
        if 4*y**3+2*a*y<1:lo=y
        else:hi=y
    y=(lo+hi)/2;alpha=y*y
    return alpha,a*alpha+alpha**2-y
alpha_f,shift_f=optimum(sf)
print('fragment benchmark',ef+shift_f,'alpha',alpha_f)
for F in (2,4,16,256,4096):
    l=bloch(F);w=np.sqrt(7-l)
    eb=float(w.mean()/2);s=float((1/w).mean())
    alpha,shift=optimum(s)
    print('F',F,'backbone vacuum',eb,'s',s,'alpha',alpha,
          'limiting-functional energy',eb+shift,'excess',eb+shift-ef-shift_f)

# Rational constants used in the rigorous all-backbone comparison.
gamma=R(25,8998912)
high_gap=R(1793,9072)-R(21,128)
assert high_gap>gamma>R(1,400000)
assert R(1,4)**2==R(1,16)
assert R(35,32)*R(1,4)+R(1,16)-R(1,2)==-R(21,128)
assert R(13)**3*4==8788
assert R(50,2048*8788)==gamma
print('Uniform rational asymptotic gap >=',gamma,'approximately',float(gamma))
print('High-added-degree gap >=',high_gap,'approximately',float(high_gap))
