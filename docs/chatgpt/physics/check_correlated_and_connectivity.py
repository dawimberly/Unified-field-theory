r"""Correlated graph amplitudes and connectivity-favouring terms for the cycle backbone (Candidate A).

ASSUMED: Candidate A, U=mu=K=tau=1, t_N=1/sqrt(N-1), W=1 where finite-N triangles enter, N=12F.
States: B (cycle backbone on), F' (K66 fragments on, same N-7 dressable pairs/vertex), F (repo trial).
Part A: correlated (non-product) graph amplitudes psi(G)=sqrt(P(G)), common scalar unless stated.
Part B: candidate connectivity-favouring terms and the critical coupling g_c.
numpy + stdlib only; fixed seeds; local CPU.
"""
import numpy as np, random, time, itertools
from math import sqrt, exp, log, pi, sin, lgamma, comb
T0=time.time()

def backbone(F):
    n=12*F; A=np.zeros((n,n))
    for a in range(F):
        for i in range(6):
            for j in range(6):
                if i==j==0: continue
                A[12*a+i,12*a+6+j]=A[12*a+6+j,12*a+i]=1
        u=12*a; v=12*((a+1)%F)+6; A[u,v]=A[v,u]=1
    return A
def frag(F):
    n=12*F; A=np.zeros((n,n))
    for a in range(F):
        A[12*a:12*a+6,12*a+6:12*a+12]=1; A[12*a+6:12*a+12,12*a:12*a+6]=1
    return A
lap=lambda A: np.diag(A.sum(1))-A
def bloch_mean(g,M=256):
    t=[]
    for j in range(M):
        k=2*pi*(j+0.5)/M; tt=sqrt(324-100*sin(k/2)**2)
        for s2 in (18+tt,100*sin(k/2)**2/(18+tt)):
            s=sqrt(s2); t+=[g(s),g(-s)]
        t.append(8*g(0.))
    return sum(t)/(12*M)
scal={'B':lambda m:0.5*bloch_mean(lambda x:sqrt(7+m-x)),
      "F'":lambda m:(sqrt(1+m)+10*sqrt(7+m)+sqrt(13+m))/24}
ef=(1+10*sqrt(7)+sqrt(13))/24; sf=(1+10/sqrt(7)+1/sqrt(13))/12
E_PRODUCT=1.094303780941144; E_B_COMMON=1.094980733388616; E_F_COMMON=1.094165883489677  # 9264cc9
def golden(f,lo,hi,it=80):
    g=(sqrt(5)-1)/2; a,b=lo,hi
    for _ in range(it):
        c=b-g*(b-a); d=a+g*(b-a)
        if f(c)<f(d): b=d
        else: a=c
    x=(a+b)/2; return x,f(x)
assert abs(golden(lambda a:ef+a*(1+sf/4)+a*a-sqrt(a),1e-6,1)[1]-E_PRODUCT)<1e-12
assert abs(golden(lambda a:scal['B'](a)+a+a*a-sqrt(a),1e-6,1)[1]-E_B_COMMON)<1e-12
assert abs(golden(lambda a:scal["F'"](a)+a+a*a-sqrt(a),1e-6,1)[1]-E_F_COMMON)<1e-12
print('reference energies from 9264cc9 reproduced')

# ===================================================================== PART A
print('\n=== A0. Flip matrix elements for non-product amplitudes (exact enumeration, n=6, all 15 pairs) ===')
# psi(G)=sqrt(P0(G) e^{-X(G)}/Z); claim <sigma^x_e> = 2 sqrt(p/(1-p)) E_P[1{e off} e^{-Delta_e X/2}]
n6=6; pairs=list(itertools.combinations(range(n6),2)); M6=len(pairs); p0=0.3; kap=0.4; th=0.7
def Xof(bits):
    d=[0]*n6; on=set()
    for k,(i,j) in enumerate(pairs):
        if bits>>k&1: d[i]+=1; d[j]+=1; on.add((i,j))
    tri=sum(1 for a,b,c in itertools.combinations(range(n6),3) if (a,b) in on and (a,c) in on and (b,c) in on)
    return kap*sum(x*x for x in d)+th*tri
Xs=np.array([Xof(b) for b in range(1<<M6)]); ks=np.array([bin(b).count('1') for b in range(1<<M6)])
P=p0**ks*(1-p0)**(M6-ks)*np.exp(-Xs); P/=P.sum(); psi=np.sqrt(P)
for k in (0,7):
    idx=np.arange(1<<M6); direct=np.sum(psi*psi[idx^(1<<k)])
    off=(idx>>k&1)==0; formula=2*sqrt(p0/(1-p0))*np.sum(P[off]*np.exp(-(Xs[idx[off]^(1<<k)]-Xs[off])/2))
    assert abs(direct-formula)<1e-12
# strict fixed degree: uniform superposition of perfect matchings (added degree exactly 1)
match=[b for b in range(1<<M6) if ks[b]==3 and all(sum(1 for k,(i,j) in enumerate(pairs) if b>>k&1 and v in (i,j))==1 for v in range(n6))]
amp=np.zeros(1<<M6); amp[match]=1/sqrt(len(match))
assert len(match)==15 and all(abs(np.sum(amp*amp[np.arange(1<<M6)^(1<<k)]))<1e-15 for k in range(M6))
print('   tilted-amplitude flip formula verified (degree+triangle tilt); fixed-degree support gives <sigma^x_e>=0 exactly')

print('\n=== A1. Strict fixed added degree r (any regular/degree-constrained ensemble) ===')
eB0=scal['B'](0); eF0=scal["F'"](0)
print(f'   flip=0 => e >= vacuum + U r^2; best r=0: bare B {eB0:.9f}, bare F\' {eF0:.9f} (B-F\' {eB0-eF0:+.3e}); '
      f'both exceed the product benchmark by {eF0-E_PRODUCT:.4f}')

print('\n=== A2. Degree-weighted Gibbs amplitudes P ∝ prod Bern(p) * prod_i phi(a_i)  (all phi) ===')
# large-N saddle: added degrees iid pi(a) ∝ lam^a phi(a)/a!, lam^2 = abar*c (c=pD).
# flip/site = (sum_a sqrt((a+1) pi_a pi_{a+1}))^2 / sqrt(abar) = <b>^2/sqrt(<n>),  psi_a=sqrt(pi_a)
NF=40; nn=np.arange(NF); bm=np.diag(np.sqrt(nn[1:]),1)
def e_dw(psi,kind):
    pr=psi**2; m=(nn*pr).sum(); n2=(nn*nn*pr).sum(); bx=psi@bm@psi
    return n2+scal[kind](m)-bx*bx/sqrt(m), m, n2, bx
def gs(beta,mu):
    w,V=np.linalg.eigh(np.diag(nn**2+mu*nn)-beta*(bm+bm.T)); return np.abs(V[:,0])
def nelder(f,x0,step=0.1,it=300):
    pts=[np.array(x0,float)]+[np.array(x0,float)+step*np.eye(len(x0))[i] for i in range(len(x0))]
    vals=[f(p) for p in pts]
    for _ in range(it):
        o=np.argsort(vals); pts=[pts[i] for i in o]; vals=[vals[i] for i in o]
        c=np.mean(pts[:-1],0); r=c+(c-pts[-1]); fr=f(r)
        if fr<vals[0]:
            e=c+2*(c-pts[-1]); fe=f(e)
            pts[-1],vals[-1]=(e,fe) if fe<fr else (r,fr)
        elif fr<vals[-2]: pts[-1],vals[-1]=r,fr
        else:
            k=c+0.5*(pts[-1]-c); fk=f(k)
            if fk<vals[-1]: pts[-1],vals[-1]=k,fk
            else: pts=[pts[0]+0.5*(q-pts[0]) for q in pts]; vals=[f(q) for q in pts]
    i=int(np.argmin(vals)); return pts[i],vals[i]
# Poisson check: coherent psi reproduces the product functional
lam=0.13; psiP=np.exp(-lam/2)*np.array([sqrt(lam**a/np.exp(lgamma(a+1))) for a in nn])
assert abs(e_dw(psiP,"F'")[0]-(scal["F'"](lam)+lam+lam*lam-sqrt(lam)))<1e-12
DW={}
for kind in ('B',"F'"):
    x,v=nelder(lambda z:e_dw(gs(z[0],z[1]),kind)[0],[0.3,1.0])
    ps=gs(*x); E,m,n2,bx=e_dw(ps,kind); DW[kind]=(E,m,n2,bx,ps)
    rng=np.random.default_rng(3); ok=0
    for _ in range(300):
        q=np.abs(ps+1e-3*rng.normal(size=NF)*(ps>1e-9)); q/=np.linalg.norm(q); ok+=e_dw(q,kind)[0]>=E-1e-12
    assert ok==300
    print(f'   {kind:2s}: E*={E:.9f}  mean added degree={m:.6f}  Var={n2-m*m:.6f} (Poisson would be {m:.6f})  '
          f'flip={bx*bx/sqrt(m):.6f}  pi(0..3)={np.round(ps[:4]**2,6)}  C12~pi0^12={ps[0]**24:.4f}')
gdw=DW['B'][0]-DW["F'"][0]
print(f'   B-F\' (both degree-weighted) = {gdw:+.6e};  vs common-scalar product gap {E_B_COMMON-E_F_COMMON:+.6e}')
print(f'   B_dw - product benchmark = {DW["B"][0]-E_PRODUCT:+.6e};  F\'_dw - product benchmark = {DW["F\'"][0]-E_PRODUCT:+.6e}')
# rigorous ordering inside the saddle functional: E_B(psi)-E_F'(psi)=scal_B(m)-scal_F(m) >= (125/384)(13+m)^-3.5
for m in (0.01,0.1,DW['B'][1],0.5,1.0):
    assert scal['B'](m)-scal["F'"](m)>=125/384*(13+m)**-3.5
assert 1+scal["F'"](1.0)-1-DW["F'"][0]>125/(384*10290)   # m>=1: <b>^2<=<n> gives E>=m^2+scal-sqrt(m)
print(f'   saddle-level bound: min E_B - min E_F\' >= 25/790272 = {25/790272:.3e} for every degree weighting phi')

# MCMC verification of the saddle at finite N for the optimal phi (birth-death Metropolis, exact proposals)
def mcmc(A0,psi,c,steps,seed,thin=25,burn=30000):
    n=len(A0); D=n-7; p=c/D; r=p/(1-p); pr=psi**2; m=(nn*pr).sum(); lamb=sqrt(m*c)
    f=np.array([-(log(max(pr[a],1e-300))+lgamma(a+1)-a*log(lamb)) for a in nn]); f-=f[0]
    f=np.minimum(f,700.)
    base=np.array([(i,j) for i in range(n) for j in range(i+1,n) if A0[i,j]]); nhost=n*(n-1)//2-len(base)
    isb=A0.astype(bool); rng=random.Random(seed); on=set(); onl=[]; a=[0]*n; meas=[]
    dF=lambda x: f[x+1]-f[x] if x+1<NF else 700.
    for s in range(steps+burn):
        if rng.random()<0.5:
            while True:
                i=rng.randrange(n); j=rng.randrange(n)
                if i!=j and not isb[i,j] and (min(i,j),max(i,j)) not in on: break
            acc=r*(nhost-len(on))/(len(on)+1)*exp(-dF(a[i])-dF(a[j]))
            if rng.random()<acc: e=(min(i,j),max(i,j)); on.add(e); onl.append(e); a[i]+=1; a[j]+=1
        elif onl:
            k=rng.randrange(len(onl)); i,j=onl[k]
            acc=len(on)/(r*(nhost-len(on)+1))*exp(dF(a[i]-1)+dF(a[j]-1))
            if rng.random()<acc: on.remove(onl[k]); onl[k]=onl[-1]; onl.pop(); a[i]-=1; a[j]-=1
        if s>=burn and s%thin==0:
            av=np.array(a); w=np.exp(-0.5*np.array([dF(x) for x in av]))
            S=(w.sum()**2-(w*w).sum())/2-np.sum(w[base[:,0]]*w[base[:,1]])
            if onl: o=np.array(onl); S-=np.sum(w[o[:,0]]*w[o[:,1]])
            meas.append((av.mean(),(av*av).mean(),2*sqrt(r)*S/(n*sqrt(n-1))))
    mm=np.array(meas); return mm.mean(0), mm.std(0)*sqrt(50/len(mm))
for kind,Agen in (('B',backbone),("F'",frag)):
    E,m,n2,bx,ps=DW[kind]
    for F in (16,32):
        mu,se=mcmc(Agen(F),ps,m,400000,100+F)
        print(f'   MCMC {kind:2s} F={F} (400000 steps, seed {100+F}): mean {mu[0]:.4f}+-{se[0]:.4f} (saddle {m:.4f})  '
              f'E[a^2] {mu[1]:.4f}+-{se[1]:.4f} ({n2:.4f})  flip {mu[2]:.4f}+-{se[2]:.4f} (saddle {bx*bx/sqrt(m):.4f}, finite-N lower)')
print(f'   elapsed {time.time()-T0:.0f}s')

print('\n=== A3. Stiffness-correlated (base-aware) edge weights, frozen scalar, F=64 ===')
# product with p_ij = t^2/(l_i+l_j+c_ij)^2, l_i=1+2 alpha_i, c_ij=(C_ii+C_jj-2C_ij)/4 (stationarity), t^2=1/(N-1)
def hetero(A0):
    n=len(A0); w,V=np.linalg.eigh(np.eye(n)+lap(A0)); C=(V/np.sqrt(w))@V.T; e0=0.5*np.sqrt(w).sum()/n
    cst=(np.diag(C)[:,None]+np.diag(C)[None,:]-2*C)/4; allow=(A0==0)&~np.eye(n,dtype=bool); t2=1/(n-1)
    def energy(Pm):
        al=Pm.sum(1); deg=np.sum(Pm*(1-Pm),1)+al*al
        return e0+deg.mean()+np.sum(Pm*cst)/(2*n)-np.sum(2*sqrt(t2)*np.sqrt(Pm*(1-Pm)))/(2*n)
    al=np.full(n,0.13)
    for _ in range(200):
        l=1+2*al; Pm=np.where(allow,t2/(l[:,None]+l[None,:]+cst)**2,0.); al=Pm.sum(1)
    Eh=energy(Pm); D=allow.sum(1)[0]
    au,Eu=golden(lambda a: energy(np.where(allow,a/D,0.)),1e-4,1.0)
    return Eh,Eu,al.mean(),al.std()
for kind,Agen in (('B',backbone),("F'",frag)):
    Eh,Eu,am,asd=hetero(Agen(64))
    print(f'   {kind:2s}: uniform-p frozen {Eu:.9f} | stiffness-weighted {Eh:.9f} | gain {Eu-Eh:.2e} | added degree {am:.4f} (site spread {asd:.1e})')
print(f'   elapsed {time.time()-T0:.0f}s')

print('\n=== A(ii). Triangle-avoiding weights exp(-theta T), theta->inf on base-triangle pairs, finite N exact ===')
def exact_product(A0,Pm,W=1.0):
    n=len(A0); al=Pm.sum(1); deg=np.mean(np.sum(Pm*(1-Pm),1)+al*al)
    c=A0@A0; t2=np.sum(np.triu(Pm*c,1)); t1=np.sum(np.triu(A0*(Pm@Pm),1)); t0=np.trace(Pm@Pm@Pm)/6
    w=np.linalg.eigvalsh(np.eye(n)+lap(A0)+lap(Pm))
    fl=np.sum(np.triu(2*np.sqrt(Pm*(1-Pm)),1))/(n*sqrt(n-1))
    return 0.5*np.sqrt(w).sum()/n+deg+W*(t2+t1+t0)/n-fl
for F in (2,4,8):
    out=[]
    for kind,Agen in (('B',backbone),("F'",frag)):
        A0=Agen(F); n=len(A0); allow=(A0==0)&~np.eye(n,dtype=bool); c=A0@A0; D=n-7
        if F==2 and kind=='B':   # closed-form cross-check of the general product evaluator (9264cc9 formulas)
            a=0.1; p=a/D; Pm=np.where(allow,p,0.)
            tri=15*p+3*(n-12)*p*p+((n-1)*(n-2)/6-15-3*(n-12))*p**3
            ref=0.5*np.sqrt(np.linalg.eigvalsh(np.eye(n)+lap(A0)+lap(Pm))).sum()/n+a*(1-p)+a*a+tri-sqrt(D/(n-1))*sqrt(a*(1-p))
            assert abs(exact_product(A0,Pm)-ref)<1e-12
        _,E0=golden(lambda a: exact_product(A0,np.where(allow,a/D,0.)),1e-4,0.6,50)
        av=allow&(c==0); _,E1=golden(lambda a: exact_product(A0,np.where(av,a/D,0.)),1e-4,0.6,50)
        out.append((kind,E0,E1,((allow&(c>0)).sum(1)).mean()))
    (k1,b0,b1,nb),(k2,f0,f1,nf)=out
    print(f'   F={F}: B uniform {b0:.6f} avoid {b1:.6f} ({nb:.3f} pairs/vertex removed) | F\' uniform {f0:.6f} avoid {f1:.6f} ({nf:.3f} removed) | '
          f'B-F\' {b0-f0:+.2e} -> {b1-f1:+.2e}')
print(f'   elapsed {time.time()-T0:.0f}s')

# ===================================================================== PART B
print('\n=== B1. KMS closed-path term H_B = -g_B sum_a sum_L r^L/L! P(a,L) (Eqs. 21-24) ===')
def cycles_per_site(A,L):
    n=len(A); nb=[list(np.flatnonzero(A[i])) for i in range(n)]; cnt=0
    def dfs(start,v,depth,vis):
        nonlocal cnt
        for w in nb[v]:
            if w==start and depth==L: cnt+=1
            elif w>start and w not in vis and depth<L:
                vis.add(w); dfs(start,w,depth+1,vis); vis.remove(w)
    for s in range(n): dfs(s,s,1,{s})
    return cnt/2*L*2/n        # cycles (each found twice, directions) * L vertices * 2 orientations / N = mean P(a,L)
PB={L:cycles_per_site(backbone(4),L) for L in (4,6)}; PF={L:cycles_per_site(frag(4),L) for L in (4,6)}
assert PF[4]==150   # K66: 75 four-cycles through each vertex, two orientations
for L in (4,6):
    print(f'   L={L}: mean P(a,L) backbone {PB[L]:.4f}  fragments {PF[L]:.4f}  -> E_B(B)-E_B(F\') per site = +g_B r^{L}/{L}! * {PF[L]-PB[L]:.4f}')
print('   B is locally a subgraph of K66 (one edge removed per block); cycles using cross links have length >= 4F,')
print('   so for every g_B>0 and every r the KMS loop term RAISES the backbone relative to F\': no positive g_c exists.')
print('   Valence term (Eq. 17): depends only on degrees; identical for B and F\' at equal amplitudes -> zero difference.')

print('\n=== B2. Component-count term H_C = +g * (number of connected components)  [ASSUMED, not in KMS] ===')
def kappa(d):        # ER Theorem 6: components/vertex for mean degree d (=2c in ER notation)
    if d<=1: return 1-d/2
    y=d*exp(-d); lo,hi=0.,1.
    for _ in range(200):
        x=(lo+hi)/2
        if x*exp(-x)<y: lo=x
        else: hi=x
    x=(lo+hi)/2; return (x-x*x/2)/d
# check against direct block-graph sampling (F' block graph is G(F,q), q=1-(1-p)^144)
rng=np.random.default_rng(5); Fb=2000
for a in (0.1,0.14):
    q=1-(1-a/(12*Fb-7))**144; comps=[]
    for _ in range(10):
        U=rng.random((Fb,Fb))<q; U=np.triu(U,1); par=list(range(Fb))
        def fd(x):
            while par[x]!=x: par[x]=par[par[x]]; x=par[x]
            return x
        for i,j in zip(*np.nonzero(U)):
            ri,rj=fd(i),fd(j)
            if ri!=rj: par[ri]=rj
        comps.append(len({fd(x) for x in range(Fb)})/Fb)
    print(f'   alpha={a}: block-graph components/block sampled {np.mean(comps):.4f}+-{np.std(comps)/sqrt(10):.4f} vs ER formula {kappa(12*a):.4f}')
EFp=lambda a: scal["F'"](a)+a+a*a-sqrt(a); E0f=lambda a: ef+a*(1+sf/4)+a*a-sqrt(a)
def gcrit(Eref,target):
    lo,hi=0.,1.
    for _ in range(60):
        g=(lo+hi)/2; _,v=golden(lambda a: Eref(a)+g*kappa(12*a)/12,1e-4,1.5,80)
        if v<target: lo=g
        else: hi=g
    g=(lo+hi)/2; a,_=golden(lambda a: Eref(a)+g*kappa(12*a)/12,1e-4,1.5,80); return g,a
gF,aF=gcrit(EFp,E_B_COMMON); g0,a0=gcrit(E0f,E_B_COMMON)
print(f'   per-site term for F\' at the common optimum alpha=0.13324: g*{kappa(12*0.133237631280190)/12:.5f};  backbone: g/N -> 0')
print(f'   g_c (backbone common scalar beats F\' common scalar, F\' re-optimising alpha) = {gF:.5f}  (F\' alpha moves to {aF:.4f})')
print(f'   g_c (backbone common scalar beats the original frozen product benchmark)    = {g0:.5f}  (alpha -> {a0:.4f})')
print(f'   naive (fixed alpha) estimate: gap/term = {(E_B_COMMON-E_F_COMMON)/(kappa(12*0.133237631280190)/12):.5f}')

print('\n=== B3. Fiedler (algebraic connectivity) reward -g*lambda_2(L_G) ===')
for F in (8,16,32,64):
    w=np.linalg.eigvalsh(lap(backbone(F)))
    print(f'   F={F}: backbone lambda_2 = {w[1]:.3e}; per-site reward g*lambda_2/N = g*{w[1]/(12*F):.2e}')
print('   lambda_2 is one eigenvalue: per-site effect O(1/N) (and lambda_2(B) ~ 1/F^2), so g_c grows faster than N: not extensive.')
print(f'\nALL CHECKS PASSED  total {time.time()-T0:.0f}s')
