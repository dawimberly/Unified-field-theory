import json,numpy as np,matplotlib;matplotlib.use("Agg");import matplotlib.pyplot as plt
def load(t):
    o=json.load(open(f"{t}/signals.json"));s=np.array(o["sig"]);return s[s[:,0]>=0.2e-9]
def spec(t,y,win="hann",pad=8):
    y=y-y.mean();n=len(y);w=np.hanning(n) if win=="hann" else np.ones(n)
    return np.fft.rfftfreq(pad*n,t[1]-t[0])/1e9,np.abs(np.fft.rfft(y*w,pad*n))/w.sum()
cols={"mz_ring":1,"mz_string":2,"Mz_total":6,"mphi_ring":7}
tags=["rs_oop2","rs_oop1","so_oop2","so_oop1"]
for nm,c in cols.items():
    print("==",nm)
    for t in tags:
        s=load(t);dt=s[1,0]-s[0,0];out=[]
        for win,t1 in (("hann",None),("rect",None),("hann",2.5e-9)):
            ss=s if t1 is None else s[s[:,0]<=t1]
            f,a=spec(ss[:,0],ss[:,c],win)
            m=(f>1.6)&(f<2.6);b=(f>0.8)&(f<1.6)
            i=np.argmax(a*m);j=np.argmax(a*b)
            # local max near 2
            loc=[k for k in np.where(m)[0] if a[k]>=a[k-1] and a[k]>=a[k+1]]
            pk=", ".join(f"{f[k]:.2f}" for k in loc)
            out.append(f"{win}{'2.3' if t1 else 'full'}: max1.6-2.6 {f[i]:.2f} A={a[i]:.2e} (max0.8-1.6 {f[j]:.2f} A={a[j]:.2e}); peaks:{pk}")
        print(t);[print("   ",x) for x in out]
fig,ax=plt.subplots(2,1,figsize=(9,8))
for t,col in zip(tags,["C0","C0","C2","C2"]):
    s=load(t);sc=2 if t.endswith("oop1") else 1;ls="-" if t.endswith("oop2") else "--"
    for j,c in enumerate((1,2)):
        f,a=spec(s[:,0],s[:,c]);m=f<6
        ax[j].semilogy(f[m],a[m]*sc,col,ls=ls,lw=1,label=t+(" x2" if sc>1 else ""))
ax[0].axvspan(1.6,2.6,color="y",alpha=0.15);ax[1].axvspan(1.6,2.6,color="y",alpha=0.15)
for x in (1.14,2.23,3.32):
    for k in (0,1): ax[k].axvline(x,color="gray",ls=":",lw=0.8)
ax[0].set_title("mz in torus mask (R0=98 nm)",fontsize=9);ax[1].set_title("mz on string (rho<25 nm)",fontsize=9)
for k in (0,1): ax[k].legend(fontsize=7);ax[k].grid(alpha=0.3);ax[k].set_xlabel("f (GHz), Hann, 9.8 ns")
fig.suptitle("PHY-118 PRELIMINARY: FeGe 150 mT, ring+string vs string-only, oop pulse 2/1 mT",fontsize=10)
plt.tight_layout();plt.savefig("rvs_final.png",dpi=110)
