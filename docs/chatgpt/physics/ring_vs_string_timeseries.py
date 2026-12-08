import json,numpy as np,matplotlib;matplotlib.use("Agg");import matplotlib.pyplot as plt,sys
tag=sys.argv[1];o=json.load(open(f"{tag}/signals.json"));s=np.array(o["sig"]);t=s[:,0]*1e9
print(o.keys());print("cols",o.get("cols"))
fig,ax=plt.subplots(4,1,figsize=(9,10))
for j,(c,n) in enumerate(((1,"mz_ring"),(2,"mz_string"),(3,"Rring"))):
    ax[j].plot(t,s[:,c],lw=0.6);ax[j].set_ylabel(n)
    print(n,"first/last mean", s[t<1,c].mean(), s[t>9,c].mean(), "std early/late", s[(t>0.2)&(t<2.5),c].std(), s[t>7.5,c].std())
# sliding spectrogram mz_ring
y=s[:,1];dt=(s[1,0]-s[0,0]);W=int(2.5e-9/dt);
for k,t0 in enumerate(np.arange(0.2,7.4,1.2)):
    i0=int(t0*1e-9/dt);seg=y[i0:i0+W]-y[i0:i0+W].mean();w=np.hanning(len(seg));F=np.abs(np.fft.rfft(seg*w,8*len(seg)));f=np.fft.rfftfreq(8*len(seg),dt)/1e9
    m=f<5;ax[3].semilogy(f[m],F[m],lw=0.8,label=f"{t0:.1f}-{t0+2.5:.1f} ns")
    sel=(f>0.5)&(f<4);loc=[i for i in np.where(sel)[0] if F[i]>=F[i-1] and F[i]>=F[i+1]];top=sorted(loc,key=lambda i:-F[i])[:4]
    print(f"win {t0:.1f}: ", sorted([(round(f[i],2),round(F[i]/F[top[0]],2)) for i in top]))
ax[3].legend(fontsize=7);plt.tight_layout();plt.savefig(f"ts_{tag}.png",dpi=90)
