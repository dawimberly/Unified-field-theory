import sys; sys.argv=["x","/workspace/uft-work/runs/phy118","/tmp/mmx"]
src=open("/workspace/uft-work/repo/docs/chatgpt/physics/ring_vs_string_modemap.py").read()
src=src[:src.index("# figure")]
exec(src)
import numpy as np
# mid-plane fractions
mid_t=(np.hypot(rho_xy-R0,0)<40); mid_s=rho_xy<25; mid_e=(np.abs(Xz)>Lx/2-30)|(np.abs(Yz)>Lx/2-30)
print("mid-plane area fractions torus %.3f string %.3f edge %.3f"%(mid_t.mean(),mid_s.mean(),mid_e.mean()))
for tag in ("rs_oop2","so_oop2"):
    P2=np.abs(maps[tag][0][iz])**2
    print(tag,"midplane power torus %.3f string %.3f edge %.3f"%(P2[mid_t].sum()/P2.sum(),P2[mid_s].sum()/P2.sum(),P2[mid_e].sum()/P2.sum()))
# time-half maps
def ft_seg(M,t,fq,a,b):
    m=(t>=a)&(t<=b); tt=t[m]; w=np.hanning(m.sum()); Ms=M[m]
    Ms=(Ms-Ms.mean(0))*w[:,None,None,None]
    return np.tensordot(np.exp(-2j*np.pi*fq*1e9*tt),Ms,axes=1)
for (a,b) in ((0.2e-9,5e-9),(5e-9,10e-9)):
    A=ft_seg(*data["rs_oop2"][:2],frs,a,b);B=ft_seg(*data["so_oop2"][:2],fso,a,b)
    print("half %.1f-%.1f ns overlap amp 3D %.3f complex 3D %.3f"%(a*1e9,b*1e9,ov_amp(A,B),ov_cplx(A,B)))
    for tag,F in (("rs",A),("so",B)):
        P2=np.abs(F[iz])**2; prof=np.array([P2[(rho_xy>=c)&(rho_xy<c+10)].mean() for c in rb]); prof/=prof.max()
        print("   ",tag,"radial:"," ".join("%.2f"%v for v in prof))
# component? check rs at 1.70 and 1.93 and so at 1.33
for fq in (1.33,1.70,1.93,3.25):
    A=ft(data["rs_oop2"][0],t,fq);B=ft(data["so_oop2"][0],t,fq)
    print("at %.2f GHz overlap amp 3D %.3f ; rs torus frac %.3f so torus frac %.3f"%(fq,ov_amp(A,B),np.abs(A[torus]**2).sum()/np.abs(A**2).sum(),np.abs(B[torus]**2).sum()/np.abs(B**2).sum()))
