"""PHY-139: candidate lengths from the knot model vs the smearing window. Pre-registered in knot-model-lengths-prereg-2026-12-08.md. Stdlib only."""
import math, json
c=299792458.0
hbar_eVs=6.582119569e-16
hbarc_eVm=hbar_eVs*c            # eV m
hbar=1.054571817e-34
me=9.1093837139e-31
mec2_eV=510998.95069
lP=1.616255e-35
mP=2.176434e-8
lC=3.8615926744e-13            # reduced Compton
a0=5.29177210544e-11
IE={"He":24.58741,"H2":15.42593}
LO,HI=10.6e-9,43e-6
S_LO,S_HI=21.04e-6/2,21.04e-6*2
rows=[]
def add(i,name,val,elig,note=""):
    rows.append(dict(id=i,name=name,val=val,elig=elig,note=note))
# A1, A2
for t in (0.35e-18,0.9e-18,0.14572e-18):
    add("A1","c*tau_c, tau_c=%.5g as"%(t*1e18),c*t,True)
    add("A2","sqrt(hbar*tau_c/me), tau_c=%.5g as"%(t*1e18),math.sqrt(hbar*t/me),True)
# B1: PHY-106 table (REPO)
B1={0.15:7.13e-12,0.25:4.40e-12,0.5:2.30e-12,1.0:1.38e-12,1.5:1.17e-12,1.77:1.15e-12,2.0:1.14e-12,3.0:1.26e-12}
add("B1","knot rms, hbar~=0.15..3 (min)",min(B1.values()),True,"range straddles window? no")
add("B1","knot rms, hbar~=0.15..3 (max)",max(B1.values()),True)
# B2: Mode A
for g,L0 in (("A",2.80e-10),("C",2.84e-10)):
    add("B2","Mode A L0 grid %s"%g,L0,True)
    add("B2","Mode A rms 2.185*L0 grid %s"%g,2.185*L0,True)
L0A=2.80e-10
# C1
Elock=0.1286*mec2_eV
add("C1","hbar c / (0.1286 m_e c^2) = hbar c/%.1f keV"%(Elock/1e3),hbarc_eVm/Elock,True)
# C2, C3
for k,v in IE.items():
    add("C2","hbar c/IE (%s)"%k,hbarc_eVm/v,False,"per target")
    L0=69.09*hbarc_eVm/v   # PHY-90: E0=IE/69.09, L0=g*hbar c/E0, g=1
    add("C3","PHY-90 L0 g=1 (%s)"%k,L0,False,"free g")
    add("C3","PHY-90 rms 2.185*L0 g=1 (%s)"%k,2.185*L0,False,"free g")
add("C4","FeGe L=kappa A/D (REPO)",2.78e-9,False,"one material")
add("C4","FeGe knot ~11 nm (REPO)",11e-9,False,"one material")
# D
for i,w,n in (("D1",0.433,"magnon gap"),("D2",0.708,"2*rotor"),("D3",0.181,"tilt")):
    add(i,"lambda=2 pi L0/omega, %s omega=%.3f (Mode A grid A)"%(n,w),2*math.pi*L0A/w,True)
# E
R_B2=2.185*L0A
add("E1","sqrt(R_ModeA * l_P)",math.sqrt(R_B2*lP),True)
add("E2","sqrt(c*0.9as * l_P)",math.sqrt(c*0.9e-18*lP),True)
add("E3","lambda_C * mP/me",lC*mP/me,True)
out=[]
for r in rows:
    v=r["val"]
    r["in"]= LO<v<=HI
    r["strong"]= S_LO<=v<=S_HI
    r["factor_to_window"]= (LO/v if v<=LO else (v/HI if v>HI else 1.0))
    out.append(r)
    print("%-3s %-62s %10.3e m  in=%-5s strong=%-5s elig=%-5s x%.3g to window"%(r["id"],r["name"],v,r["in"],r["strong"],r["elig"],r["factor_to_window"]))
elig=[r for r in out if r["elig"]]
print("eligible rows:",len(elig)," eligible in window:",sum(r["in"] for r in elig)," strong:",sum(r["strong"] for r in elig))
print("ineligible in window:",[ (r["id"],r["name"]) for r in out if (not r["elig"]) and r["in"]])
# context: tau_c needed
for tgt in (LO,21.04e-6):
    print("tau_c needed for c*tau_c = %.3g m: %.3g s"%(tgt,tgt/c))
print("ratio of needed tau_c (10.6 nm) to 0.9 as: %.3g"%((LO/c)/0.9e-18))
# max eligible below window: closest
print("closest eligible below window:",max((r for r in elig if r["val"]<=LO),key=lambda r:r["val"])["name"])
print("closest eligible above window:",[r["name"] for r in elig if r["val"]>HI])
json.dump(out,open("/workspace/uft-work/runs/phy139/results.json","w"),indent=1)
