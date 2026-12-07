# PHY-118 part 2: ring + string vs string-only control at 150 mT (PRELIMINARY)

**Question (one).** Is PHY-116's R1 ≈ 2 GHz line a real ring mode? The alternatives:
- it is already in the string-only spectrum;
- it moves with the box;
- it is a window artifact, i.e. the 1.14 / 2.23 / 3.32 GHz "comb" with Δ ≈ 1.09 GHz flagged in Claude review 2.

**Status:** runs in progress. This section is updated as results arrive.

## Setup
- **Solver and material:** OOMMF 2.1a0 with Oxs_DMI_T and demag, free surfaces. Zheng et al. 2023 FeGe constants (CITED, as in PHY-116).
- **Geometry:** 320 × 320 × 180 nm block, 5-nm cells; 150 mT.
- **(a) String only:** relaxed from a single Bloch skyrmion string in a uniform +z start (no ring; `NORING=1`).
  - Result: a full-thickness string (on-axis mz ≈ −0.95 to −0.99) in the canted background (mean mz 0.43).
  - Its mid-plane core is fatter than in ring + string (radius ≈ 25 nm vs ≈ 10 nm), because the ring squeezes the string. So the object is not the same string.
- **(b) Ring + string:** the PHY-116 relaxed state `s4_B150_str1_64`.
- **Kick:** out-of-plane pulse, 2 mT and 1 mT, 20 ps.
- **Dynamics:** RK45, α = 0.005, 10-ns ringdown, snapshots every 20 ps (Nyquist 25 GHz).
- **Signals:**
  - mz in a fixed torus mask (R0 = 98 nm, tube radius 40 nm, at z = 0), the same mask for (a) and (b);
  - mz on the string (ρ < 25 nm);
  - ring radius.
- **FFT:**
  - the first 0.2 ns are dropped;
  - Hann and rectangular windows on the full ≈ 9.8 ns, giving resolution ≈ 0.1 GHz (rectangular) or a ≈ 0.2 GHz Hann main lobe;
  - also Hann on 0.2–2.5 ns, to reproduce PHY-116's window;
  - amplitudes are normalised by the window sum.
- **(c) Box test (if time allows):** a 352-nm block with ring + string.

Relaxed states: `physics/ring_vs_string_relaxed.png` (left: string only; right: ring + string; red = mz −1).
