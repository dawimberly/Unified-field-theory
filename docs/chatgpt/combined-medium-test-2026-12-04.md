# Stage 3: one combined medium — condensate + compact U(1) flux strings (PHY-70, 2026-12-04)

**Status: DRAFT — runs in progress (checkpoints /tmp/em3).** Script: [physics/combined_medium_test.py](physics/combined_medium_test.py).

## Question
Put the stage-1 condensate (defocusing GP; gives the acoustic metric) and the stage-2 compact U(1) Coulomb-phase
flux-string sector (gives the photon) into **one medium**, coupled minimally and locally, and ask:
1. Do the light cone c_γ and sound cone c_s coincide without tuning? (GW170817 bound.)
2. Does the photon see the condensate's acoustic metric ("one metric for both")?
3. Can a point defect end flux lines (carry charge)?

## Model (ASSUMED)
3D periodic lattice, spacing 1, ħ = m = 1:

H = Σ_x [½ Σ_i |e^{−iqA_i}ψ_{x+i} − ψ_x|² + g/2 (|ψ|² − n0)²] + Σ_l E_l²/(2ε0) + Σ_p κ0 n^p (1 − cos B_p)

- p = 0: decoupled sectors (control). p = 1: the condensate density sets the gauge stiffness locally, with feedback κ0 e_B on ψ.
- q = 0: neutral condensate. q ≠ 0: charged condensate (Anderson–Higgs control).
- Symplectic split integrator (kick E, drift A, RK4 for ψ), dt = 0.05.

(results to follow)
