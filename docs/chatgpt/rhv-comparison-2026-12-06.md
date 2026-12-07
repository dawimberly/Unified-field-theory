# Is our fermion-on-hopfion setup the same problem as Ran, Hosur & Vishwanath? (PHY-98, 2026-12-06)

Read-only comparison, no new simulations. Sources fetched this session:
- Ran, Hosur & Vishwanath, arXiv:1003.1964v2 (PDF and ar5iv HTML; abstract from https://arxiv.org/abs/1003.1964). Title: "Fermionic Hopf solitons and Berry's phase in topological surface superconductors."
- Amari, Iida & Sawado, arXiv:1910.10431v1 (abstract and ar5iv HTML), "Statistical nature of Skyrme-Faddeev models in 2+1 dimensions and normalizable fermions."
Our setup is as written in [`fermion-binding-2026-12-06.md`](fermion-binding-2026-12-06.md) (PHY-95, c90b7a9) and the two spectral-flow notes (PHY-96/97). Repo notes only; no paper edit.

**Verdict (DERIVED from the comparison, not a simulation result):** the two problems are **not the same**, so PHY-96/97 are **not a fair reproduction** of Ran–Hosur–Vishwanath (RHV). They are a fair test of a different question (an extra Dirac fermion Yukawa-coupled to a Skyrme–Faddeev hopfion). The negative spectral-flow results do not refute RHV.

## Their setup (CITED, paraphrased with equation numbers)

**Hamiltonian and dimension.** Low-energy theory, 4×4 Dirac matrices acting on a four-component ψ (spin × sublattice/orbital): \(H_D=\psi^\dagger[v_F\boldsymbol{\alpha}\cdot\mathbf{p}+m\beta_0]\psi\), with \((\alpha_1,\alpha_2,\alpha_3,\beta_0)\) anticommuting, and \(\beta_5=\alpha_1\alpha_2\alpha_3\beta_0\). Onsite singlet pairing \(H_{\rm pair}=\Delta\psi^\dagger\beta_5\psi^\dagger+\mathrm{h.c.}\) is added, and the Nambu form is their Eq. (1):

\[
H_f=\begin{pmatrix}\psi^\dagger&\psi\end{pmatrix}
\begin{pmatrix}-iv_F\boldsymbol{\alpha}\cdot\boldsymbol{\partial}+m\beta_0&\Delta\beta_5\\ \Delta^*\beta_5&-iv_F\boldsymbol{\alpha}\cdot\boldsymbol{\partial}+m\beta_0\end{pmatrix}
\begin{pmatrix}\psi\\ \psi^\dagger\end{pmatrix}.
\]

The spectrum is \(\epsilon=\pm\sqrt{v_F^2p^2+M^2}\) with \(M^2=m^2+|\Delta|^2\). In the Majorana basis this is an **8-component** fermion; their Eq. (5) is

\[
H=\mathbf{\Psi}^\dagger v_F(-i\partial_i\alpha_i)\mathbf{\Psi}+M\mathbf{\Psi}^\dagger(n_1\beta_0+n_2\beta_5\eta_x+n_3\beta_5\eta_z)\mathbf{\Psi},
\]

with \(n_1\) the insulator mass and \(n_2,n_3\) the superconductivity masses, and five anticommuting 4×4 Dirac matrices (their Eq. (6)). The tight-binding realization uses a four-component \(\psi_k\) (two orbitals \(\tau\) and two spins \(\sigma\)) plus the same pairing: \(\mathcal{H}_k=-2t\sum_a\alpha_a\sin k_a-m\beta_0[\lambda+\sum_a(\cos k_a-1)]\), \((\vec{\alpha},\beta_0)=(\tau_x\sigma_x,\tau_x\sigma_y,-\tau_y,\tau_z)\), and \(H_{\rm pair}(k)=\Delta[\psi_k^\dagger]^T\sigma_y\psi_{-k}^\dagger+\mathrm{h.c.}\).

**Order-parameter manifold.** A three-component real vector \(\vec{n}=(\mathrm{Re}\,\Delta,\mathrm{Im}\,\Delta,m)\) (or \((n_1,n_2,n_3)\) in Eq. (5)), restricted to the unit sphere, "so that \(\hat{n}=(n_1,n_2,n_3)\) is a unit vector living on \(S^2\)." The space is also written \(SU(2)/U(1)=S^2\). Three mass terms; they anticommute with one another and with the three kinetic matrices, so the local gap is \(M|\hat{n}|\) (DERIVED from their \(M^2=m^2+|\Delta|^2\)). This is the same Clifford count as ours (six anticommuting 8×8 matrices), not a larger mass manifold (not \(S^3\) or \(S^4\)).

**Texture.** Not a bulk Skyrme–Faddeev hopfion. It is a **torus of strong topological insulator in vacuum, with superconducting pairing on the surface and unit phase winding about both cycles of the torus** (their Fig. 2). "The unit linking of these curves indicates this is the Hopf mapping." The Hopf map \(f_H:\vec{r}\to\hat{n}\) (Fig. 1) is the topological type: preimages of two points on \(S^2\) are linked, \(\pi_3(S^2)=\mathbb{Z}\). A hedgehog (vortex core on the TI surface, where all three components of \(\vec{n}\) vanish) is discussed only as a singular auxiliary: they "only consider smooth textures of the \(\vec{n}\) field, where the single particle gap is nonzero everywhere."

**Path.** Linear interpolation of the **pairing only**, with the TI torus held fixed: \(\Delta(x,\lambda)=(1-\lambda)\Delta_0(x)+\lambda\Delta_1(x)\), \(\lambda=0\to 1\). \(\Delta_0\) is constant (real) over the surface; \(\Delta_1\) has unit winding on both torus cycles (the Hopf texture). "On the way, the gap must close since the two textures differ in topology." Parameters in Fig. 3: \(t=M=\lambda=1\), \(|\Delta|=1\), torus \(R_1=13\), \(R_2=5\).

**What crosses, and why.** "Exactly one pair of \(\pm E\) eigenvalues are pumped through zero energy." This "signals a change in the fermion parity of the ground state." Argument (not an Atiyah–Singer zero-mode count): a single-site model \(H=E_0(c^\dagger c-cc^\dagger)=E_0(2\hat{n}-1)\) changes the ground-state fermion number when \(E_0\) crosses zero; equivalently, the **Pfaffian** of the Hamiltonian in the Majorana basis is the fermion parity, and "a single Hopf texture … has a negative sign" while the trivial texture is positive. The topological number is the **Hopf invariant**; odd Hopf number means odd fermion parity, so "the Hopf texture is a fermion." Control: "No such odd level crossings occur for topologically trivial textures (eg. phase winding through only one cycle of the torus)" (Fig. 3, bottom). They also describe a hedgehog–antihedgehog process (Fig. 5): creating a pair, rotating one by \(2\pi\), and annihilating yields a Hopf texture and flips the Majorana-mode sign, "consistent with our results."

## Amari–Iida–Sawado, one line (CITED)
In 2+1 dimensions, fermions coupled to baby-Skyrme / \(\mathbb{CP}^N\) solitons: "The number of fermionic levels crossing zero is always equal to the topological charge of the field." Relevant as a spectral-flow precedent, but a different dimension and a different soliton (planar baby skyrmions, not a 3D Hopf texture).

## Our setup, point by point

| | RHV (CITED) | PHY-95/96/97 (our notes) |
|---|---|---|
| Fermion | The TI electrons themselves (mean-field \(H_f\)) | An **extra** 8-component Dirac field, Yukawa-coupled to a fixed hopfion (ASSUMED) |
| \(H\) | Eq. (1)/(5): \(m\beta_0\) plus pairing \(\Delta\beta_5\) (Nambu or Majorana) | \(H=\boldsymbol{\alpha}\cdot\mathbf{p}+g\sum_a n_a\beta\tau_a\) (Dirac × isospin) + \(\Gamma_7\) Wilson term |
| Dimension | 8 (Nambu or Majorana) | 8 |
| Mass manifold | \(S^2\), three anticommuting masses, gap \(\propto\|n\|\) | \(S^2\), three anticommuting masses, gap \(\propto g\|n\|\) — **algebraically similar** (DERIVED) |
| Texture | Torus of TI + surface pairing with windings on both cycles | Relaxed κ=0.5 Skyrme–Faddeev hopfion, \(n\to e_3\) at infinity |
| Path | Pairing-only linear interpolation, TI torus fixed | PHY-96: polar angle scaled at \(\|n\|=1\); PHY-97: \(m=(1-s)e_3+s\,n_{\rm knot}\), zero only on a thin ring |
| What was tested | Fermion parity of the texture itself | Binding / spectral flow of the extra fermion |
| Result claimed | Exactly one \(\pm E\) pair crosses; Hopf texture is a fermion | In-gap bound pair (PHY-95); **no** crossing (PHY-96/97) |

The Clifford algebra (six anticommuting 8×8 matrices, local gap \(g\|n\|\)) is close enough that a basis change could match Eq. (5) (UNVERIFIED as an explicit unitary, but the count agrees). That is not enough to make the problems the same.

## Was our test fair?
**No, as a reproduction of RHV; yes, as a test of our own question.**

Reasons it is not a fair RHV test (DERIVED):
1. **Different object.** RHV ask whether the Hopf texture of the TI+SC order parameter *is itself a fermion* (statistics transmutation after integrating out the TI electrons). We asked whether an additional Dirac fermion binds to, or is pumped by, a Skyrme–Faddeev hopfion.
2. **Different texture.** A toroidal TI with surface pairing is not the bulk hopfion we used, even though both are maps of Hopf number 1 into \(S^2\).
3. **Different path.** They interpolate only \(\Delta\) on a surface where the insulator mass already vanishes, so \(\vec{n}\) can go to zero on the TI surface and "the gap must close." Our PHY-96 path keeps \(\|n\|=1\) (gap cannot close). Our PHY-97 path zeros \(m\) only on a thinly resolved ring in the bulk, with no pre-existing surface Dirac cone; the gap stayed open (\(\min|E|\approx 0.57\) at \(h=0.4\)).

So PHY-96/97 do not undercut RHV's claim, and our PHY-95 bound state remains a result about the Yukawa hopfion, not about their superconducting TI.

## Minimal change for a fair reproduction (recommended next lean run)
Implement **their** tight-binding Hamiltonian (the paragraph "Numerical Calculation," recovered as Eq. (1) at long wavelength) on a **torus-shaped strong topological insulator**, gap the surface with onsite singlet pairing, and linearly interpolate \(\Delta(\lambda)=(1-\lambda)\Delta_0+\lambda\Delta_1\) exactly as in their Fig. 3, with a one-cycle-winding control. Do not couple an extra flavour and do not use our Skyrme–Faddeev background. Success means exactly one \(\pm E\) pair crosses for the two-cycle (Hopf) interpolation and none for the one-cycle control, at parameters of the same type as theirs (\(t=M=\lambda=1\), \(|\Delta|=1\)).

A half-measure — putting their Eq. (5) onto our hopfion, or adding a fourth mass component — would still not be their problem, because the geometry and the interpolation would remain ours.

**Labels:** CITED: all RHV and Amari quotations and paraphrases above (fetched 2026-12-06 from arXiv/ar5iv). DERIVED: the comparison table, the unfairness of PHY-96/97 as an RHV test, the local-gap algebra. ASSUMED: none new. UNVERIFIED: an explicit unitary equivalence of our six matrices with their Eq. (5)–(6). No paper edit; no outreach.
