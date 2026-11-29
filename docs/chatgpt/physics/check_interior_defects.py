"""DERIVED: independent Fraction check of the existing star witness and defect constants.
No numerical eigensolver or third-party library is used.
ASSUMED: the operator reductions stated in the associated report.
"""
from fractions import Fraction as R
from math import isqrt
import json
from pathlib import Path
root=Path(__file__).resolve().parent

def compositions(total,parts):
    if parts==1:
        yield (total,)
    else:
        for k in range(total+1):
            for rest in compositions(total-k,parts-1):
                yield (k,)+rest
states=[m for m in compositions(12,4) if m!=(12,0,0,0)]
idx={m:i for i,m in enumerate(states)}
cert=json.loads((root/'scalar-relaxed-isolation-witness.json').read_text())
assert cert['L']=='-237/100' and cert['ell']=='46/5' and cert['beta']=='100/1157'
v=[int(s) for s in cert['v']]
assert len(v)==len(states)==454 and min(v)>0
Q=10**12
r=[(sum(R(m[n])*(n*n+R(n,20)) for n in range(4))-R(100,1157)*m[3]+R(237,100))*v[i] for i,m in enumerate(states)]
edges=0
for j,m in enumerate(states):
    for n in range(3):
        if not m[n]:
            continue
        dest=list(m);dest[n]-=1;dest[n+1]+=1
        i=idx.get(tuple(dest))
        if i is None:
            continue
        k=(n+1)*m[n]*(m[n+1]+1)
        u=isqrt(k*Q*Q)+1
        assert (u-1)**2<=k*Q*Q<u*u
        b=R(u,2*Q)
        r[j]-=b*v[i];r[i]-=b*v[j]
        edges+=1
assert edges==1091 and min(r)>0
margin=min(z/x for z,x in zip(r,v))
assert margin==R(3999999998514810764853,344011282004000000000000)

# Exact polynomial identities for the bad-fragment lower cost.
def fbad(n):
    return max(n-6,0)**2+R(n,20)-R(max(n-6,0),10)
for n in (0,1,5,6,7,8,20):
    lhs=fbad(n)-R(n,5)+R(9,10)
    rhs=R(3,20)*(6-n) if n<=6 else (n-6)*(R(n)-R(25,4))
    assert lhs==rhs and rhs>=0
# For ALL integers n>=7, both factors in the second identity are positive;
# 0<=n<=6 is the first nonnegative linear expression. Not a finite-scan proof.
per_site_bad=-R(9,10)-R(5,4)
assert per_site_bad==-R(43,20)
bad_star=12*per_site_bad
L=-R(237,100)
c0=L/12+R(1793,9072)
q_coeff=(L-bad_star)/12
assert c0==R(2,14175)
assert q_coeff==R(781,400)
assert q_coeff+R(3,2)==R(1381,400)
assert 12*q_coeff+R(1,2)==R(2393,100)
q_min=c0/(q_coeff+R(3,2))
rho_min=c0/(12*q_coeff+R(1,2))
assert q_min==R(32,783027)
assert rho_min==R(8,1356831)
print('Independent Python Fraction certificate: PASS; 454 rows,',edges,'edges')
print('Exact inherited star row margin:',margin)
print('Bad-star lower bound:',bad_star)
print('Sharp defect coefficients:',q_coeff,'and 1/2 per missing bond/site')
print('Asymptotic isolation-energy gap:',c0)
print('Necessary damaged-fragment fraction:',q_min,'approximately',float(q_min))
print('Necessary missing-bond density per site:',rho_min,'approximately',float(rho_min))
