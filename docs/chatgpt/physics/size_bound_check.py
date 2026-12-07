"""PHY-106 part 1: knot size vs electron size/compositeness bounds. Inputs from sources fetched 2026-12-06 (see note)."""
import math
# CITED inputs
lam_C = 3.8615926744e-13      # m, reduced Compton wavelength, NIST CODATA 2022 (physics.nist.gov/cgi-bin/cuu/Value?ecomwlbar)
me_MeV = 0.51099895069        # MeV, PDG 2026 (via repo note excited-lepton-bound-2026-12-06.md, fetched in PHY-101)
hbarc = lam_C*1e15*me_MeV     # MeV fm  (DERIVED from the two CITED values)
R_rms = 2.185                 # L_unit, rms size of the relaxed knot (barrier-anchor-2026-12-06.md, PHY-98 note; 2.2 in brief)
Lam_LL = {"LEP eeee contact Lambda+_LL > 8.3 TeV (PDG 2026, BOURILKOV 01, 95% CL)": 8.3e6,
          "LEP eeee contact Lambda-_LL > 10.3 TeV (same)": 10.3e6}
R_g2 = 3.2e-19  # m, Fan et al. PRL 130, 071801 / arXiv:2209.13084: R_e < sqrt(|d(g/2)|) hbar/(mc), generic chiral-symmetry model
# DERIVED from repo model (excited_lepton_bound_results.txt, grid C): M_gs in units of model energy, E_u = m_e/M_gs
gridC = {0.25: 1.29, 0.5: 1.3657, 1.0: 1.6338, 1.5: 2.0764, 1.77: None}
# M_gs(hbar) = E_static + rot. zero-point; table values (PHY-101 note, grid C)
def Mgs(h):  # interpolate in table of results (hbar, M_gs)
    tab=[(0.1,1.2458),(0.2,1.2898),(0.5,1.3657),(1.0,1.6338),(1.5,2.0764),(2.0,2.6955),(3.0,4.4641)]
    for (a,ma),(b,mb) in zip(tab,tab[1:]):
        if a<=h<=b: return ma+(mb-ma)*(h-a)/(b-a)
    raise ValueError(h)
print("hbar*c = %.3f MeV fm (derived)"%hbarc)
print("hbar~ | M_gs | L_unit/lam_C = M_gs/hbar~ | R_rms (m) | R_rms/lam_C | R_rms/(3.2e-19 m) | R_rms/(hbar c/8.3 TeV)")
rows=[]
for h in [0.15,0.25,0.5,1.0,1.5,1.77,2.0,3.0]:
    M = Mgs(h) if h>=0.2 else None
    if M is None:
        M = 1.2458+(1.2898-1.2458)*(h-0.1)/0.1
    L_over = M/h               # L_unit = hbar c /(hbar~ E_u), E_u = m_e c^2/M_gs
    R = R_rms*L_over*lam_C
    r_g2 = R/R_g2
    r_ci = R/(hbarc*1e-15/8.3e6)
    print("%.2f | %.3f | %.2f | %.2e | %.2f | %.2e | %.2e"%(h,M,L_over,R,R_rms*L_over,r_g2,r_ci))
    rows.append((h,M,L_over,R,r_g2,r_ci))
# reviewer's static-mass version
print("reviewer-style (M=E_static 1.19): R/lam_C at hbar~=0.25, 1.8:", R_rms*1.19/0.25, R_rms*1.19/1.8)
print("contact-scale lengths hbar c/Lambda (m):", {k: hbarc*1e-15/v for k,v in Lam_LL.items()})
