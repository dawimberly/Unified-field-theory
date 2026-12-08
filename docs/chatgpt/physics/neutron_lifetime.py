"""PHY-132: neutron lifetime group tests. Implements neutron-lifetime-prereg-2026-12-08.md. PRELIMINARY."""
import numpy as np, json
from scipy.stats import chi2
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

def sym(up,dn): return 0.5*(up+dn)
# id: (tau, stat, sys_up, sys_dn, class, subclass)
D={
'MUSEDINOVIC2025':(877.82,.22,.20,.17,'B','magnetic'),
'EZHOV2018':(878.3,1.6,1.0,1.0,'B','magnetic'),
'PATTIE2018':(877.7,.7,.4,.2,'B','magnetic'),
'SEREBROV2018':(881.5,.7,.6,.6,'B','material'),
'ARZUMANOV2015':(880.2,1.2,0,0,'B','material'),
'STEYERL2012':(882.5,1.4,1.5,1.5,'B','material'),
'PICHLMAIER2010':(878.5+2.2,1.3,1.2,1.2,'B','material'),   # placeholder fixed below
'SEREBROV2005':(878.5,.7,.3,.3,'B','material'),
'JPARC2024':(877.2,1.7,4.0,3.6,'E','beam-e'),
'YUE2013':(887.7,1.2,1.9,1.9,'P','beam-p'),
'BYRNE1996':(889.2,3.0,3.8,3.8,'P','beam-p'),
'WILSON2021':(887.,14.,7.,3.,'S','space'),
}
D['PICHLMAIER2010']=(880.7,1.3,1.2,1.2,'B','material')   # PDG 2026: 880.7 +-1.3 +-1.2
def sig(k,big=False):
    t,s,u,d,_,_=D[k]; sy=max(u,d) if big else sym(u,d)
    return np.hypot(s,sy)
def wm(vals,errs):
    v=np.array(vals); e=np.array(errs); w=1/e**2; mu=(w*v).sum()/w.sum(); se=w.sum()**-.5
    n=len(v); c2=((v-mu)**2*w).sum(); dof=n-1
    p=chi2.sf(c2,dof) if dof>0 else np.nan
    S=max(1.,np.sqrt(c2/dof)) if dof>0 else 1.
    return dict(mu=mu,se=se,S=S,sse=se*S,chi2=c2,dof=dof,p=p,n=n)
def grp(keys,over=None,big=()):
    over=over or {}
    v=[over.get(k,(D[k][0],))[0] for k in keys]
    e=[over[k][1] if k in over else sig(k,k in big) for k in keys]
    return wm(v,e)
B=[k for k in D if D[k][4]=='B']; E=['JPARC2024']; P=['YUE2013','BYRNE1996']; S_=['WILSON2021']
N=B+E+S_
out={}
# validation gate
g=grp(B); out['bottle']=g
out['gate_PDG_8']=g
g8=grp(B+['YUE2013']); out['S8_PDG+YUE']=g8
def tension(a,b,scaled=True):
    ea=a['sse'] if scaled else a['se']; eb=b['sse'] if scaled else b['se']
    return abs(a['mu']-b['mu'])/np.hypot(ea,eb)
def verdict(Nk,Pk,over=None,big=()):
    gn=grp(Nk,over,big); gp=grp(Pk,over,big) if len(Pk)>1 else dict(mu=D[Pk[0]][0],se=sig(Pk[0]),S=1,sse=sig(Pk[0]),chi2=0,dof=0,p=np.nan,n=1)
    Bk=[k for k in Nk if D[k][4]=='B']; gb=grp(Bk,over,big)
    # T_JB
    jt=D['JPARC2024'][0]; 
    if 'JPARC2024' in Nk:
        ju,jd=D['JPARC2024'][2],D['JPARC2024'][3]
        side=ju if gb['mu']>jt else jd   # error pointing toward bottle mean
        sj=np.hypot(D['JPARC2024'][1],side) if 'JPARC2024' not in big else sig('JPARC2024',True)
        tjb=abs(jt-gb['mu'])/np.hypot(sj,gb['sse'])
    else: tjb=np.nan
    tpn=tension(gp,gn); 
    if gn['p']<=0.05 or (tjb==tjb and tjb>=2): v='NOT CONFINED'; clause='p(T_N)<=0.05' if gn['p']<=0.05 else 'T_JB>=2'
    elif tpn>=3: v='CONFINED'; clause='-'
    else: v='UNDETERMINED'; clause='T_PN<3'
    return dict(N=gn,P=gp,B=gb,TPN=tpn,TPN_unscaled=tension(gp,gn,False),TJB=tjb,verdict=v,clause=clause)
prim=verdict(N,P); out['primary']=prim
# groups table
out['groups']={'B':grp(B),'B_mag':grp([k for k in B if D[k][5]=='magnetic']),'B_mat':grp([k for k in B if D[k][5]=='material']),
  'E':dict(mu=877.2,se=sig('JPARC2024'),S=1,sse=sig('JPARC2024'),chi2=0,dof=0,p=np.nan,n=1),'P':grp(P),'N':grp(N),'N_noJ':grp([k for k in N if k!='JPARC2024']),'B+E':grp(B+E)}
# LOO
loo={}
for k in N:
    Nk=[x for x in N if x!=k]; r=verdict(Nk,P); loo['N-'+k]=r
for k in P:
    r=verdict(N,[x for x in P if x!=k]); loo['P-'+k]=r
out['loo']=loo
# D2: largest pull
gn=prim['N']; pulls={k:(D[k][0]-gn['mu'])/sig(k) for k in N}; out['pulls']=pulls
# sensitivities
sv={}
sv['S1 P=YUE only']=verdict(N,['YUE2013'])
sv['S2 P=cited 888.0+-2.0']=None
# S3: add fill-dump to B (correlated; sens)
D['FILLDUMP2022']=(877.1,2.6,.8,.8,'B','magnetic'); sv['S3 +fill&dump']=verdict(N+['FILLDUMP2022'],P); del D['FILLDUMP2022']
D['LUNAR2025_m1']=(777.6,11.7,0,0,'S','space'); sv['S4 +Lunar2025 m1']=verdict(N+['LUNAR2025_m1'],P); del D['LUNAR2025_m1']
sv['S5 J-PARC larger side err']=verdict(N,P,big=('JPARC2024',))
sv['S6 UCNtau new-data-only']=verdict(N,P,over={'MUSEDINOVIC2025':(877.96,np.hypot(.37,.0))})
sv['S7 no J-PARC']=verdict([k for k in N if k!='JPARC2024'],P)
# S2 manual
gcited=dict(mu=888.0,se=2.0,S=1,sse=2.0); sv['S2 P=cited 888.0+-2.0']=dict(TPN=tension(gcited,prim['N']))
out['sens']=sv
# D2 remove largest-pull bottle
worst=max(B,key=lambda k:abs(pulls[k])); out['worst']=worst
# remove each bottle one at a time -> p(T_N)
# D4 delta chi2 N with/without J
cN=grp(N); cNo=grp([k for k in N if k!='JPARC2024']); out['D4']=dict(dchi2=cN['chi2']-cNo['chi2'],p=chi2.sf(cN['chi2']-cNo['chi2'],1))
# hypothesis separation
tj=877.2; sj=sig('JPARC2024'); muB=out['groups']['B']['mu']; muP=out['groups']['P']['mu']
out['sep']=dict(chi2_B=((tj-muB)/sj)**2,chi2_P=((tj-muP)/sj)**2,dchi2=((tj-muP)/sj)**2-((tj-muB)/sj)**2,
   JvsP=abs(tj-muP)/np.hypot(max(D['JPARC2024'][2],D['JPARC2024'][3])*0+D['JPARC2024'][2] and np.hypot(1.7,4.0),out['groups']['P']['sse']))
# required sigma_J: |muP-muB| >= k*sqrt(sJ^2+sigP^2)
dmu=abs(muP-muB); sP=out['groups']['P']['sse']; sB=out['groups']['B']['sse']
def need(k): return np.sqrt(max((dmu/k)**2-sP**2,0))
out['need']=dict(dmu=dmu,s3=need(3),s5=need(5),s3_withB=np.sqrt(max((dmu/3)**2-sP**2-sB**2,0)),s5_withB=np.sqrt(max((dmu/5)**2-sP**2-sB**2,0)))
# plot
fig,ax=plt.subplots(figsize=(9,7))
order=[('B','material'),('B','magnetic'),('E','beam-e'),('P','beam-p'),('S','space')]
ylab=[];y=0;col={'B':'tab:blue','E':'tab:green','P':'tab:red','S':'tab:gray'}
ypos={}
for c,sc in order:
    ks=[k for k in D if D[k][4]==c and D[k][5]==sc]
    for k in ks:
        if k=='PICHLMAIER2010': pass
        ax.errorbar(D[k][0],y,xerr=sig(k),fmt='o',color=col[c],capsize=3); ylab.append((y,k)); ypos[k]=y; y+=1
    y+=0.6
G=out['groups']
ax.axvspan(G['N']['mu']-G['N']['sse'],G['N']['mu']+G['N']['sse'],color='tab:blue',alpha=.2,label=f"N (B+E+S) mean {G['N']['mu']:.1f}±{G['N']['sse']:.1f} (S={G['N']['S']:.2f})")
ax.axvspan(G['P']['mu']-G['P']['sse'],G['P']['mu']+G['P']['sse'],color='tab:red',alpha=.2,label=f"P (proton beam) mean {G['P']['mu']:.1f}±{G['P']['sse']:.1f}")
ax.axvspan(G['B']['mu']-G['B']['sse'],G['B']['mu']+G['B']['sse'],color='tab:cyan',alpha=.25,label=f"B (bottle) mean {G['B']['mu']:.1f}±{G['B']['sse']:.1f} (S={G['B']['S']:.2f})")
ax.set_yticks([a for a,_ in ylab]); ax.set_yticklabels([b for _,b in ylab],fontsize=8); ax.invert_yaxis()
ax.set_xlim(860,900); ax.set_xlabel('neutron lifetime τ (s)  [total error bars; Wilson 2021 truncated at axis]')
ax.set_title('PHY-132 PRELIMINARY: neutron lifetime by method class'); ax.legend(loc='lower left',fontsize=8)
plt.tight_layout(); plt.savefig('physics/neutron_lifetime_2026-12-08.png',dpi=130)
def clean(o):
    if isinstance(o,dict): return {k:clean(v) for k,v in o.items()}
    if isinstance(o,(np.floating,float)): return float(o)
    if isinstance(o,(np.integer,)): return int(o)
    return o
json.dump(clean(out),open('/workspace/uft-work/runs/phy132/results.json','w'),indent=1,default=str)
def f(g): return f"mu={g['mu']:.2f} se={g['se']:.2f} S={g['S']:.2f} sse={g['sse']:.2f} chi2={g['chi2']:.2f}/{g['dof']} p={g['p']:.3g}"
print('GATE PDG8',f(out['gate_PDG_8'])); print('S8 +YUE',f(g8))
for k,v in G.items(): print(k,f(v))
print('PRIMARY',prim['verdict'],prim['clause'],'TPN %.2f (unscaled %.2f) TJB %.2f'%(prim['TPN'],prim['TPN_unscaled'],prim['TJB']))
print('pulls',{k:round(v,2) for k,v in pulls.items()})
for k,r in loo.items(): print(k,r['verdict'],r['clause'],'N:',f(r['N']),'TPN %.2f TJB %.2f'%(r['TPN'],r['TJB']))
for k,r in sv.items(): print(k,r.get('verdict'),r.get('clause'),'TPN %.2f'%r['TPN'],('N p=%.3g mu=%.2f S=%.2f TJB=%.2f'%(r['N']['p'],r['N']['mu'],r['N']['S'],r['TJB'])) if 'N' in r else '')
print('D4',out['D4']); print('sep',out['sep']); print('need',out['need'])
