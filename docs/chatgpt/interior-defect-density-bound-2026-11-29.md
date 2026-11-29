# Interior relaxation: a positive missing-bond density is necessary

**DERIVED — Continuation, November 29, 2026.** Read the current research index and scalar-relaxed isolation checkpoint before this step. This quantifies the robustness of that bound to internal-edge changes, rather than assuming the fixed-interior decomposition remains valid.

## 1. Sector, observables and result

**ASSUMED — Parameters and reference.** U=mu=K=tau=1, W>=0, t_N=1/sqrt(N-1), N=12F, F>=2. Fix a reference partition into F labeled twelve-site blocks and a K_(6,6) reference graph inside each block. ALL actual internal edges, external edges and scalar states may now vary and entangle. The reference is used only to define observables and comparisons; it is not imposed as a physical constraint.

**DERIVED — Definitions.** Let M_- count absent bonds among the 36F occupied reference bonds. Define rho_-=<M_->/N. Let B_a project onto block a missing at least one reference bond, and q_F=(1/F)sum_a<B_a>. An arbitrary number of the other 30 internal edges per block may be occupied without contributing to B_a. Let p_F be the average probability of zero external degree for a reference block, and r_F the average probability that a block both retains every reference bond and has zero external degree. Then

$$0\leq r_F\leq p_F,\quad r_F+q_F\leq1,\quad
q_F\leq12\rho_-\leq36q_F.$$

**DERIVED — Full-state conditional bound.** For arbitrary pure or mixed states of all graph qubits and scalars,

$$\boxed{e_F-e_{\rm product}\geq\frac2{14175}
+\frac{79}{400}r_F-\frac{781}{400}q_F-\frac12\rho_-
-\frac{\sqrt{r_F(1-q_F-r_F)}}{\sqrt{12}}
-\frac{11}{2\sqrt{N-1}}.}\tag{1}$$

Here e_F=E_F/N per original site, and e_product is the same limiting optimized independent external-link benchmark as in the preceding checkpoints. It is not claimed to be the unrestricted ground energy.

**DERIVED — Simple removal-density form.** A weaker but directly useful consequence is

$$\boxed{e_F-e_{\rm product}\geq\frac2{14175}
-\frac{2393}{100}\rho_-
-\frac{\sqrt{p_F}}{\sqrt{12}}
-\frac{11}{2\sqrt{N-1}}.}\tag{2}$$

Thus p_F tending to zero and rho_- tending to zero imply liminf(e_F-e_product)>=2/14175. Subextensive expected reference-bond removal cannot evade the obstruction, even with arbitrary added internal edges and arbitrary graph–scalar entanglement.

**DERIVED — Necessary defects for a possible escape.** If p_F tends to zero and e_F<=e_product+o(1), then necessarily

$$\boxed{\liminf\rho_-\geq\frac8{1356831}
\simeq5.8960917019\times10^{-6},}$$
$$\boxed{\liminf q_F\geq\frac{32}{783027}
\simeq4.0867045453\times10^{-5}.}$$

These are conservative necessary lower bounds, not optimal thresholds, predictions, or a proof that an escaping state exists at these densities. The finite-N error in (1)-(2) is explicit and can dominate these small constants at accessible N.

**DERIVED — Additions alone.** If no reference bonds are removed, arbitrary internal additions do not evade the asymptotic no-go: rho_-=q_F=0, while their normalized internal flip contribution per site still vanishes. The actual internal graphs need not equal K_(6,6).

**UNVERIFIED — Remaining problem.** Finite-density internal bond removal/rearrangement may or may not provide a competitive vanishing-isolation state. The bound becomes inconclusive in part of that regime. It is reference-partition dependent, not a basis-free theorem excluding every connected graph state. No spin-two sector, constraint algebra, emergent dimension or Einstein limit is established.

## 2. Scalar energy with missing reference bonds

**DERIVED — Uniform repair cost.** For each graph configuration G, add back its M_-(G) missing reference bonds while retaining every other edge. Along any one-edge interpolation S(u)=I+L(u)>=I,

$$\frac{d}{du}\frac12\operatorname{Tr}\sqrt{S(u)}
=\frac14 b^TS(u)^{-1/2}b\leq\frac12,\quad b=e_i-e_j.$$

The repaired graph contains the full reference interior graph plus the original external edges, and possibly additional internal edges. Scalar vacuum energy is monotone under added positive spring edges. Hence

$$e_\phi(G)\geq e_\phi(G_{\rm ref+external})-M_-(G)/2.$$

This lower bound is valid regardless of the number of added internal edges.

**DERIVED — Retained external-spring estimate.** Apply the previous degree-six external clipping estimate only to G_ref+external. With k_i its external degrees, define

$$j(n)=n/20-(n-6)_+/10.$$

The previous scalar inequality and repair estimate give

$$e_\phi(G)\geq Ne_f+\sum_i j(k_i)-M_-(G)/2.$$

The graph-block operator inequality H_phi(G)>=e_phi(G)I extends this to arbitrary scalar states and graph–scalar entanglement without an adiabatic assumption.

## 3. Good and damaged blocks: degree costs and external flips

**DERIVED — Good block.** When all reference bonds in a block are present, each site's internal degree is at least six. Added internal bonds can only increase it, so (d_i-6)^2>=k_i^2. Its lower external-star functional remains g(n)=n^2+j(n), with half of each incident external flip. The existing certified hard-star bound is L=-237/100, and its vacuum-to-nonvacuum coupling norm is at most sqrt(3).

**DERIVED — Damaged block.** For any internal pattern, the internal degree is nonnegative. Therefore

$$(d_i-6)^2\geq(k_i-6)_+^2.$$

A uniform lower degree-plus-spring cost on a damaged block is

$$f(n)=(n-6)_+^2+j(n).$$

This permits more local degree choices than actual graph consistency would allow, which lowers the comparison energy and is therefore safe for a lower bound.

**DERIVED — Exact bad-star bound.** For every integer n>=0,

$$f(n)-n/5+9/10=
\begin{cases}
(3/20)(6-n),&0\leq n\leq6,\\
(n-6)(n-25/4),&n\geq6.
\end{cases}$$

The second expression is zero at n=6 and positive at every integer n>=7. Thus f(n)-n/5>=-9/10. Completing a square gives

$$-(a+a^\dagger)/2\geq-n/5-5/4.$$

For twelve auxiliary occupation modes the damaged-star operator is consequently bounded below by

$$12(-9/10-5/4)=-129/5.$$

The edge-permutation and absolute-amplitude comparison is valid as before: physical external raising amplitudes have magnitude at most sqrt(n+1)/2. Unlike the good hard-star bound, this unconditional damaged-star bound needs no new finite matrix certificate.

**DERIVED — Conditional good-star expectation.** Good/damaged projectors depend only on internal occupations and commute with all external-star operators. For block a, write q_a=<B_a> and r_a=<(I-B_a)P_a>, where P_a projects onto zero external degree. Conditioning the external marginal on a good block gives

$$\langle(I-B_a)h_{\rm good,a}\rangle
\geq L(1-q_a-r_a)-2\sqrt3\sqrt{r_a(1-q_a-r_a)}.$$

The corresponding damaged contribution is at least -(129/5)q_a. Summing is valid for arbitrary global entanglement; no product-state assumption is used.

## 4. Internal flip contribution and sum

**DERIVED — Internal coherence is included.** There are 66F=11N/2 possible internal edges, including 36F reference bonds and 30F nonreference bonds. The commuting internal Pauli flips have total operator norm t_N*66F. Thus their contribution obeys

$$\langle V_{\rm internal}\rangle/N\geq-11/[2\sqrt{N-1}].$$

This step accounts for coherent superpositions of internal patterns. It is not legitimate simply to discard these off-diagonal terms at finite N.

**DERIVED — Average bound.** Cauchy-Schwarz gives

$$F^{-1}\sum_a\sqrt{r_a(1-q_a-r_a)}
\leq\sqrt{r_F(1-q_F-r_F)}.$$

Combining the good/damaged star terms, repair loss -<M_->/2, the internal-flip norm, and the nonnegative triangle cost gives

$$e_F\geq e_f-\frac{79}{400}(1-q_F-r_F)
-\frac{43}{20}q_F-\frac12\rho_-
-\frac{\sqrt{r_F(1-q_F-r_F)}}{\sqrt{12}}
-\frac{11}{2\sqrt{N-1}}.$$

Use the previously proved product upper bound e_product-e_f<=-1793/9072. Since 1793/9072-79/400=2/14175 and 43/20-79/400=781/400, equation (1) follows. Equation (2) follows by dropping the positive r term, bounding the square root by sqrt(p_F), and using q_F<=12rho_-.

**DERIVED — Necessary fractions.** Also rho_-<=3q_F. The asymptotic coefficients are therefore

$$781/400+(1/2)3=1381/400,\qquad
12(781/400)+1/2=2393/100.$$

Dividing 2/14175 by these coefficients gives the two necessary defect bounds in section 1. No finite graph scan establishes these inequalities; the proof is the operator comparison and exact scalar arithmetic above.

## 5. Verification and next dependency

**DERIVED — Independent language verification.** The existing scalar-relaxed JavaScript verifier was downloaded at the current branch and successfully executed with Node. A separate Python standard-library implementation regenerated the histogram matrix and verified all 454 witness rows using Fraction arithmetic, reproducing the exact minimum row margin

$$3999999998514810764853/344011282004000000000000.$$

The Python check also verified the defect constants and the displayed piecewise identity at boundary/control points; the symbolic factorization and integer sign argument above establish its all-n validity. JavaScript BigInt and Python Fraction are separate language implementations, not an independently audited computer-algebra-system proof.

**DERIVED — Reproduction.** Run `node docs/chatgpt/physics/verify_scalar_relaxed.mjs`, then `python -S docs/chatgpt/physics/check_interior_defects.py`. The latter uses the existing scalar-relaxed witness in the same directory. No NumPy/SciPy or paid compute is required.

**DERIVED — Sources.** Reopened the graph-state and valence discussion in Konopka, Markopoulou and Severini, Phys. Rev. D 77 (2008) 104029, https://arxiv.org/pdf/0801.0861, before the new calculation. Their full model differs. The defect extension is derived explicitly here from edge-repair bounds and the already certified star operator; it is not attributed to that paper.

**DERIVED — Closed route.** A vanishing expected density of deleted reference bonds is insufficient. Arbitrary internal additions and arbitrary scalar relaxation are already allowed in that statement. No new physical Hamiltonian term, hard degree constraint, parameter calibration or subagent was introduced.

**UNVERIFIED — Next useful step.** Quantify a genuinely finite-density, degree-preserving internal-to-external edge-rearrangement family, including its scalar cost and flip coherence. Rearranging bonds can cancel the external degree penalty, so the present damaged-block lower bound may be too loose to decide that regime. A necessary defect floor is not an existence construction and not a phase diagram.
