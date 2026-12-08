import json,numpy as np
def load(t):
    o=json.load(open(f"{t}/signals.json"));s=np.array(o["sig"]);return s
def spec(t,y,pad=16):
    y=y-y.mean();n=len(y);w=np.hanning(n)
    return np.fft.rfftfreq(pad*n,t[1]-t[0])/1e9,np.abs(np.fft.rfft(y*w,pad*n))/w.sum()
for t in ["rs_oop2","so_oop2"]:
  s=load(t)
  for c,nm in ((1,"mz_ring"),(2,"mz_string")):
    row=[]
    for a0,a1 in ((0.2,5.0),(5.0,9.98)):
      m=(s[:,0]>=a0*1e-9)&(s[:,0]<=a1*1e-9);ss=s[m]
      f,a=spec(ss[:,0],ss[:,c]);sel=(f>1.5)&(f<2.7)
      loc=[i for i in np.where(sel)[0] if a[i]>=a[i-1] and a[i]>=a[i+1]]
      ref=a[(f>0.8)&(f<1.6)].max()
      row.append(f"{a0}-{a1}ns: "+", ".join(f"{f[i]:.2f}({a[i]:.1e}, /low={a[i]/ref:.2f})" for i in loc))
    print(t,nm," | ".join(row))
