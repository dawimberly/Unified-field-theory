r"""Graph-dependent (entangled) scalar states on the connected cycle backbone (Candidate A).

ASSUMED: Candidate A, U=mu=K=tau=1, t_N=1/sqrt(N-1), W=1, N=12F.
Trial |Psi> = sum_G sqrt(P_p(G)) |G> (x) |chi_G>, P_p = independent Bernoulli(p) on the dressed
edges (fixed edges exactly on), chi_G = Gaussian ground state of
    S_lam(G) = Sbar + lam (S(G) - Sbar),  S(G) = I + L_G,  Sbar = E[S(G)].
lam=0 is the common scalar of 9264cc9; lam=1 is the conditional optimum chi_G = vacuum of S(G).
DERIVED energy (all terms):
  degree  alpha(1-p)+alpha^2;  triangles W<T>/N (closed forms, verified in 9264cc9);
  scalar  E_G[ (Tr Om_lam + Tr S(G) Om_lam^-1)/4 ]/N ;
  flip    -sqrt(D/(N-1)) sqrt(alpha(1-p)) * Obar,  Obar = E_{e, G\e} <chi_{G\e}|chi_{G+e}>,
  Gaussian overlap <chi_A|chi_B> = det(Om_A Om_B)^(1/4) / det((Om_A+Om_B)/2)^(1/2).
Lower bound for ANY graph-dependent scalar with these amplitudes: replace scalar by E_G[Tr sqrt S(G)]/2N
and Obar by 1.
Exact sampling over the dressed edges, fixed seeds, numpy only, local CPU.
"""
import numpy as np, time
from math import sqrt, comb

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

def state(kind,F):
    n=12*F
    if kind=='B': A0=backbone(F); allowed=lambda i,j: A0[i,j]==0
    elif kind=="F'": A0=frag(F); allowed=lambda i,j: A0[i,j]==0
    else: A0=frag(F); allowed=lambda i,j: i//12!=j//12
    E=np.array([(i,j) for i in range(n) for j in range(i+1,n) if allowed(i,j)])
    D=2*len(E)//n
    return A0,E,D

def tri(kind,n,D,p):
    if kind=='F': return 3*D*p*p+D*(n-24)*p**3/6
    return 15*p+3*(n-12)*p*p+((n-1)*(n-2)/6-15-3*(n-12))*p**3

def sqrtm(S):
    w,V=np.linalg.eigh(S); r=np.sqrt(w)
    return (V*r)@V.T, (V/r)@V.T, np.sum(np.log(r)), r.sum()

def overlap(OmA,ldA,OmB,ldB):
    return np.exp(0.25*(ldA+ldB)-0.5*np.linalg.slogdet((OmA+OmB)/2)[1])

# --------------------------------------------------------------- 0. overlap formula checks
# (i) two-mode overlap vs direct grid integration of the normalized Gaussians
SA=np.array([[2.,-.5],[-.5,1.5]]); SB=SA+np.outer([1,-1],[1,-1])
OA,_,lA,_=sqrtm(SA); OB,_,lB,_=sqrtm(SB)
x=np.linspace(-7,7,701); X,Y=np.meshgrid(x,x); Q=np.stack([X,Y],-1)
psi=lambda Om: np.linalg.det(Om)**.25/np.sqrt(np.pi)*np.exp(-0.5*np.einsum('...i,ij,...j',Q,Om,Q))
grid=np.sum(psi(OA)*psi(OB))*(x[1]-x[0])**2
assert abs(grid-overlap(OA,lA,OB,lB))<1e-10
# (ii) small-lam expansion: 1-O = (lam^2/16) sum_mn b_m^2 b_n^2/(w_m w_n (w_m+w_n)^2) + O(lam^3)
A=backbone(2); n=24; S=np.eye(n)+lap(A); b=np.zeros(n); b[0]=1; b[17]=-1
w,V=np.linalg.eigh(S); om=np.sqrt(w); bm=V.T@b
c2=np.sum(np.outer(bm**2,bm**2)/(np.outer(om,om)*np.add.outer(om,om)**2))/16
O0,_,l0,_=sqrtm(S)
for lam in (1e-2,2e-2):
    O1,_,l1,_=sqrtm(S+lam*np.outer(b,b))
    assert abs((1-overlap(O0,l0,O1,l1))/(lam**2*c2)-1)<5*lam
print('0. Gaussian overlap formula (grid integral) and lam^2 expansion verified')

# --------------------------------------------------------------- 1. sampled energies
def run(kind,F,alpha,lams,M,seed):
    A0,E,D=state(kind,F); n=12*F; p=alpha/D; m=len(E)
    I=E[:,0]; J=E[:,1]
    L0=np.eye(n)+lap(A0)
    Ld=np.zeros((n,n)); np.add.at(Ld,(I,J),-1); np.add.at(Ld,(J,I),-1)
    Ld[np.diag_indices(n)]=-Ld.sum(1)
    Sbar=L0+p*Ld
    _,Obinv,_,_=sqrtm(Sbar)
    rng=np.random.default_rng(seed)
    U=rng.random((M,m)); epick=rng.integers(0,m,M)
    out={lam:[[],[]] for lam in lams}; cv=[]; ncon=0; c12=0
    for s in range(M):
        occ=U[s]<p; e=epick[s]
        Lg=np.zeros((n,n)); i=I[occ]; j=J[occ]
        np.add.at(Lg,(i,j),-1); np.add.at(Lg,(j,i),-1); Lg[np.diag_indices(n)]=-Lg.sum(1)
        S=L0+Lg
        be=np.zeros(n); be[I[e]]=1; be[J[e]]=-1; Pe=np.outer(be,be)
        S0=S-Pe if occ[e] else S; S1=S0+Pe
        cv.append(0.25*np.sum(Obinv*(S-Sbar))/n)       # mean exactly 0 (control variate)
        for lam in lams:
            if lam==0: continue
            Om0,Oi0,ld0,_=sqrtm(Sbar+lam*(S0-Sbar)); Om1,Oi1,ld1,_=sqrtm(Sbar+lam*(S1-Sbar))
            Om,Oi=(Om1,Oi1) if occ[e] else (Om0,Oi0)
            out[lam][0].append(0.25*(np.trace(Om)+np.sum(S*Oi))/n)
            out[lam][1].append(overlap(Om0,ld0,Om1,ld1))
        # actual connectivity (union-find on occupied graph)
        par=list(range(n))
        def f(a):
            while par[a]!=a: par[a]=par[par[a]]; a=par[a]
            return a
        for a,b in list(zip(*np.nonzero(np.triu(A0))))+list(zip(i,j)):
            ra,rb=f(a),f(b)
            if ra!=rb: par[ra]=rb
        roots=[f(a) for a in range(n)]; sizes={r:roots.count(r) for r in set(roots)}
        ncon+= len(sizes)==1; c12+=sum(1 for a in range(n) if sizes[roots[a]]<=12)/n
    cv=np.array(cv)
    base=alpha*(1-p)+alpha**2+tri(kind,n,D,p); fl=sqrt(D/(n-1))*sqrt(alpha*(1-p))
    w=np.linalg.eigvalsh(Sbar); common=0.5*np.sqrt(w).sum()/n
    res={0:(base+common-fl,0.0,common,1.0,0.0)}
    for lam in lams:
        if lam==0: continue
        x=np.array(out[lam][0])-cv; o=np.array(out[lam][1])
        en=x.mean()+base-fl*o.mean()
        se=sqrt(np.var(x-fl*o,ddof=1)/M)
        res[lam]=(en,se,x.mean(),o.mean(),sqrt(np.var(x,ddof=1)/M))
    return res,base,fl,ncon/M,c12/M,D

def full(kind,F,alpha,M,seed):
    r,base,fl,pc,c12,D=run(kind,F,alpha,[0,1.0],M,seed)
    J=r[0][2]-r[1][2]; P=fl*(1-r[1][3])
    lam=J/(J+P) if J>0 else 0.0                  # quadratic-model optimum, then evaluated exactly
    r2,*_=run(kind,F,alpha,[lam],M,seed)
    r[lam]=r2[lam]
    lower=base-fl+r[1][2]                         # any chi_G: O<=1, scalar >= conditional vacuum
    return r,lam,lower,r[1][4],pc,c12,J,P

def common_energy(kind,F,alpha):
    A0,E,D=state(kind,F); n=12*F; p=alpha/D
    Ld=np.zeros((n,n)); np.add.at(Ld,(E[:,0],E[:,1]),-1); np.add.at(Ld,(E[:,1],E[:,0]),-1)
    Ld[np.diag_indices(n)]=-Ld.sum(1)
    w=np.linalg.eigvalsh(np.eye(n)+lap(A0)+p*Ld)
    return 0.5*np.sqrt(w).sum()/n+alpha*(1-p)+alpha**2+tri(kind,n,D,p)-sqrt(D/(n-1))*sqrt(alpha*(1-p))

def golden(f,lo=1e-6,hi=1.0,it=60):
    g=(sqrt(5)-1)/2; a,b=lo,hi
    for _ in range(it):
        c=b-g*(b-a); d=a+g*(b-a)
        if f(c)<f(d): b=d
        else: a=c
    return (a+b)/2

def fit_min(alphas,ys):
    # model E = c0 + c1 a + c2 a^2 + c3 sqrt(a) (same functional form as the exact large-F energy)
    a=np.array(alphas); X=np.stack([np.ones_like(a),a,a*a,np.sqrt(a)],1)
    c=np.linalg.lstsq(X,np.array(ys),rcond=None)[0]
    g=np.linspace(a.min(),a.max(),2001); v=c[0]+c[1]*g+c[2]*g*g+c[3]*np.sqrt(g)
    k=int(np.argmin(v)); return g[k],v[k]

def single_edge(F=32,K=400,seed=7):
    """Leading order in alpha at large F: one added edge on the bare backbone / bare fragments.
    g = b^T Om^-1 b/4 - [Tr sqrt(S+bb^T)-Tr sqrt S]/2 ; d = 1-<chi_S|chi_S+bb^T>."""
    out={}
    for nm,A0,allowed in (('B',backbone(F),None),('F',frag(F),lambda i,j:i//12!=j//12)):
        if allowed is None: allowed=lambda i,j,A0=A0:A0[i,j]==0
        n=12*F; S=np.eye(n)+lap(A0); Om,Oi,ld,tr=sqrtm(S); rng=np.random.default_rng(seed); g=[];d=[]
        while len(g)<K:
            i,j=rng.integers(0,n,2)
            if i==j or not allowed(i,j): continue
            b=np.zeros(n); b[i]=1; b[j]=-1; Om1,_,ld1,tr1=sqrtm(S+np.outer(b,b))
            g.append(b@Oi@b/4-(tr1-tr)/2); d.append(1-overlap(Om,ld,Om1,ld1))
        out[nm]=(np.mean(g),np.std(g,ddof=1)/sqrt(K),np.mean(d),np.std(d,ddof=1)/sqrt(K))
    return out

if __name__=='__main__':
    t0=time.time()
    SAMPLES={2:20000,4:10000,8:4000}
    for F in (2,4,8):
        print(f'\n=== F={F} (N={12*F}), M={SAMPLES[F]} samples per point, seed 1000+F ===')
        R={}
        aB=golden(lambda a: common_energy('B',F,a)); aF=golden(lambda a: common_energy('F',F,a))
        grids={'B':[round(aB*k,4) for k in (0.7,0.85,1.0,1.15,1.3)]}
        grids["F'"]=grids['B']; grids['F']=[round(aF*k,4) for k in (0.7,0.85,1.0,1.15,1.3)]
        for kind in ('B',"F'",'F'):
            ac=golden(lambda a: common_energy(kind,F,a)); ec=common_energy(kind,F,ac)
            rows=[]
            for a in grids[kind]:
                r,lam,low,lse,pc,c12,J,P=full(kind,F,a,SAMPLES[F],1000+F)
                rows.append(dict(a=a,common=r[0][0],cond=r[1][0],cse=r[1][1],lam=lam,ent=r[lam][0],ese=r[lam][1],
                                 low=low,lse=lse,O=r[1][3],J=J,P=P,pc=pc,c12=c12))
                print(f'{kind:2s} a={a:.4f} common={r[0][0]:.6f} cond(lam=1)={r[1][0]:.6f}+-{r[1][1]:.1e} '
                      f'lam*={lam:.3f} E(lam*)={r[lam][0]:.6f}+-{r[lam][1]:.1e} lower={low:.6f}+-{lse:.1e} '
                      f'Obar(lam=1)={r[1][3]:.6f} J={J:.2e} P(lam=1)={P:.2e} Pr(conn)={pc:.3f} C12={c12:.4f}')
            fc=fit_min([x['a'] for x in rows],[x['common'] for x in rows])
            fe=fit_min([x['a'] for x in rows],[x['ent'] for x in rows])
            fl=fit_min([x['a'] for x in rows],[x['low'] for x in rows])
            print(f'   {kind}: common exact min a={ac:.4f} E={ec:.6f} (fit check {fc[1]:.6f}, diff {fc[1]-ec:+.1e}); '
                  f'entangled fit min a={fe[0]:.4f} E={fe[1]:.6f}; lower-bound fit min L={fl[1]:.6f}')
            R[kind]=dict(rows=rows,ec=ec,ac=ac,fe=fe,fl=fl)
        for ref in ("F'",'F'):
            gc=R['B']['ec']-R[ref]['ec']; ge=R['B']['fe'][1]-R[ref]['fe'][1]; gl=R['B']['fl'][1]-R[ref]['fe'][1]
            se=sqrt(max(x['ese'] for x in R['B']['rows'])**2+max(x['ese'] for x in R[ref]['rows'])**2)
            print(f'   B-{ref}: common {gc:+.6f} | entangled {ge:+.6f} (+-{se:.1e}) | B lower bound - {ref} entangled {gl:+.6f}')
        pw=[(x['a'],x['low']-y['ent'],sqrt(x['lse']**2+y['ese']**2)) for x,y in zip(R['B']['rows'],R["F'"]['rows'])]
        print('   pointwise (same alpha) B lower bound - F\' entangled:',' '.join(f'{a:.4f}:{d:+.2e}+-{e:.0e}' for a,d,e in pw))
        assert all(d>5*e for a,d,e in pw)
        print(f'   elapsed {time.time()-t0:.0f}s')
    print('\n=== large-F single-edge coefficients (leading order in alpha), F=32, 400 pairs, seed 7 ===')
    se=single_edge()
    a=0.1333
    for nm in ('B','F'):
        g,gs,d,ds=se[nm]; J=a/2*g; P=sqrt(a)*d
        print(f'   {nm}: g={g:.6f}+-{gs:.1e} d={d:.6f}+-{ds:.1e} | at alpha={a}: J={J:.3e} P={P:.3e} '
              f'lam*={J/(J+P):.3f} net gain J^2/(J+P)={J*J/(J+P):.3e} lam=1 net {J-P:.3e} penalty-free {J:.3e}')
    print(f'total {time.time()-t0:.0f}s')
