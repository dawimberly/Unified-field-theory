# PHY-145: OS26 n=0 squeeze, coherent terms, current data (PRELIMINARY). See prereg os26-n0-squeeze-prereg-2026-12-08.md
import numpy as np, json
G=6.67430e-11; mp=1.67262192595e-27; u=1.66053906892e-27; rp=8.4075e-16   # NIST, fetched
# LPF
S_dg=(1.74e-15)**2      # m^2 s^-4 /Hz (one-sided ASSUMED), Armano 2018
M=1.928; a=0.046; d=0.376
R=a*(3/(4*np.pi))**(1/3)
I_coh=24*np.pi*M**2/(5*R)
out={'R_eq_sphere_m':R,'I_coh':I_coh}
res={}
for rN_label,rN in [('1.0fm',1.0e-15),('sqrt(5/3) r_p',np.sqrt(5/3)*rp)]:
    N_B=M/u
    I_inc=N_B*24*np.pi*mp**2/(5*rN)
    I=I_coh+I_inc
    VN=4/3*np.pi*rN**3
    for c in [0.0,0.2]:
        D2max=3*S_dg*M**2/(8*G**2*I*(1-c))
        # interferometers
        exps={}
        # Panda: Cs-133
        lam_P=np.log(0.5/0.0086)/70.0; N_P=133*u/u  # nucleons ~ mass/u
        N_P=132.905/1.0   # Cs mass in u ~ 132.905 (ASSUMED atomic mass; nucleon count 133)
        exps['Panda2024_Cs']=(lam_P,N_P)
        t=2*0.983/160; lam_Pe=1/t; N_Pe=172e3*u/u
        exps['Pedalino2026_Na172kDa']=(lam_Pe,172e3)
        for name,(lam,Nn) in exps.items():
            S=Nn*mp**2/VN    # Sigma m_i^2/V_i, nucleons as protons' mass
            D0max=lam/(2*S)
            for kname,kap in [('OSSW_1/8',1/8),('OS26_1/4',1/4)]:
                marg=np.log10(D0max*D2max/kap)
                rstar=rN*10**(-marg/3)
                res[f'{rN_label}|c={c}|{name}|{kname}']={'D2max':D2max,'lam_max':lam,'D0max':D0max,'margin_dex':round(float(marg),2),'r_star_fm':float(rstar*1e15),'I_inc/I_coh':I_inc/I_coh}
out['results']=res
# Claude-style check: predicted lambda per nucleon at saturation (OSSW, 1 fm, c=0)
D2=3*S_dg*M**2/(8*G**2*I_coh)
D0=(1/8)/D2
out['saturated_lambda_per_nucleon_1fm']=2*D0*mp**2/(4/3*np.pi*1e-15**3)
print(json.dumps(out,indent=1))
json.dump(out,open('/workspace/uft-work/runs/phy145/results.json','w'),indent=1)
