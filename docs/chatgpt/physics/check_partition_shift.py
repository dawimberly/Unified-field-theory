"""DERIVED: cyclic half-block regrouping and reference-isolation loophole.
ASSUMED: labeled graph Hilbert space, normalized all-edge flips, unit parameters.
No sampled graph is used to infer a thermodynamic result.
"""
from fractions import Fraction as R
from math import sqrt, exp, log1p


def edges_between(a,b):
    return {tuple(sorted((i,j))) for i in a for j in b}


def components(n,edges):
    adj=[[] for _ in range(n)]
    for i,j in edges:
        adj[i].append(j);adj[j].append(i)
    unseen=set(range(n));out=[]
    while unseen:
        start=next(iter(unseen));unseen.remove(start);todo=[start];seen={start}
        while todo:
            for j in adj[todo.pop()]:
                if j in unseen:
                    unseen.remove(j);seen.add(j);todo.append(j)
        out.append(seen)
    return out

for F in (2,3,4,5):
    N=12*F
    L=[list(range(12*a,12*a+6)) for a in range(F)]
    H=[list(range(12*a+6,12*a+12)) for a in range(F)]
    ref=set().union(*(edges_between(L[a],H[a]) for a in range(F)))
    shifted=set().union(*(edges_between(L[a],H[(a+1)%F]) for a in range(F)))
    perm=list(range(N))
    for a in range(F):
        for j in range(6):perm[H[a][j]]=H[(a+1)%F][j]
    mapped={tuple(sorted((perm[i],perm[j]))) for i,j in ref}
    assert mapped==shifted and len(shifted)==36*F and not (ref&shifted)
    deg=[0]*N
    for i,j in shifted:deg[i]+=1;deg[j]+=1
    assert deg==[6]*N
    for a in range(F):
        block=set(L[a]+H[a])
        boundary=sum((i in block)!=(j in block) for i,j in shifted)
        assert boundary==72
    parts=components(N,shifted)
    assert sorted(map(len,parts))==[12]*F
    assert {frozenset(x) for x in parts}=={frozenset(L[a]+H[(a+1)%F]) for a in range(F)}
print('Exact labeled-edge and component checks passed for F=2,3,4,5')

# Rational occupation probabilities exercise exact triangle combinatorics and energy.
p=R(1,100)
F=3;N=12*F;D=N-12
L=[list(range(12*a,12*a+6)) for a in range(F)]
H=[list(range(12*a+6,12*a+12)) for a in range(F)]
newblock=[None]*N
for a in range(F):
    for i in L[a]+H[(a+1)%F]:newblock[i]=a
base=set().union(*(edges_between(L[a],H[(a+1)%F]) for a in range(F)))
def prob(i,j):
    if tuple(sorted((i,j))) in base:return R(1)
    return R(0) if newblock[i]==newblock[j] else p
tri=R(0)
for i in range(N):
    for j in range(i+1,N):
        for k in range(j+1,N):tri+=prob(i,j)*prob(i,k)*prob(j,k)
formula=N*(3*D*p*p+R(D*(N-24),6)*p**3)
assert tri==formula
for i in range(N):
    assert sum(prob(i,j) for j in range(N) if j!=i and j//12!=i//12)==6+(N-18)*p
print('Independent exact triangle and old-reference degree formulas passed')

# Illustrative optimum of the already specified independent product functional.
s=(1+10/sqrt(7)+1/sqrt(13))/12
eta=s/4; a=1+eta
lo=0.;hi=1.
for _ in range(100):
    y=(lo+hi)/2
    if 4*y**3+2*a*y<1:lo=y
    else:hi=y
y=(lo+hi)/2;alpha=y*y
ef=(1+10*sqrt(7)+sqrt(13))/24
f=(1+eta)*alpha+alpha*alpha-sqrt(alpha)
print('alpha_star',alpha,'benchmark energy/site',ef+f)
print('limiting invariant C12',exp(-12*alpha))
for F in (2,10,100,10000):
    N=12*F;D=N-12;p=alpha/D
    e=ef+alpha*(1-p)+alpha**2+eta*alpha
    e+=3*D*p*p+D*(N-24)*p**3/6
    e-=sqrt(D/(N-1))*sqrt(alpha*(1-p))
    z=exp(12*D*log1p(-p))
    print('F',F,'e-e_product',e-(ef+f),'p_reference',0,
          'reference external degree',6+(N-18)*p,'expected C12',z,
          'missing reference bonds/site',3*(1-p))
