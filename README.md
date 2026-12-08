# FF-SourceFunction

**Operator-Level Factorization Between the Femtoscopic Hadron-Hadron Source Function and QCD Dihadron Fragmentation Functions**

This repository contains the complete first-principles quantum field-theoretic analysis, adversarial obstruction proofs, and independent symbolic/numerical verification suites establishing the exact operator-level connection between two-hadron femtoscopy (the Koonin–Pratt correlation formalism) and collinear QCD extended dihadron fragmentation functions (extDiFFs) in $e^+e^- \to \gamma^*/Z^* \to h_1 h_2 X$.

---

## Executive Resolution Summary

In the strict non-commuting double limit—first the leading-twist hard collinear limit $\Lambda_{\mathrm{QCD}}/Q \to 0$ at fixed total pair momentum fraction $z \in (0,1)$, and then the low-energy elastic final-state interaction (FSI) limit $\epsilon_{\mathrm{femto}} \equiv |\mathbf{k}^*|/\Lambda_{\mathrm{had}} \to 0$ at fixed $|\mathbf{k}^* a_0| \sim \mathcal{O}(1)$:

1. **Refutation of the Naive Unconditional Conjecture:** Unconditional diagonal Koonin–Pratt factorization with a unique, $V_{12}$-independent, $L^1(\mathbb{R}^3)$ source kernel controlled solely by $\epsilon_{\mathrm{femto}} \to 0$ is **false in full generality**. Even at $\mathbf{k}^* = \mathbf{0}$, explicit closed-form obstructions arise from:
   - Asynchronous emission times ($\Delta t^* \neq 0$), governed by $\xi_{\mathrm{ET}} \equiv \tau/(M R^2) = \sqrt{2}\,\tau_s/(M R_s^2)$ ($37\%\text{--}46\%$ violation for light $\pi\pi$ pairs in compact $e^+e^-$ jets vs. $2\%\text{--}6\%$ for $DD/pp$ and PbPb);
   - Finite quantum spatial coherence ($\eta \equiv \ell_c/(2 R_s)$), yielding a linear $-\frac{4}{\pi}\eta$ shift for zero-range $1/r$ waves and up to a factor-of-$\pi$ suppression in the pure-state limit;
   - Short-range phase-equivalent unitary transformations $\hat{U} = e^{i\hat{G}}$ inducing an irreducible $\mathcal{O}((r_{\mathrm{short}}/R_s)^3)$ EFT matching-scheme shift ($\mathcal{O}((r_{\mathrm{short}}/R_s)^2)$ for dipole-asymmetric sources), Wigner-marginal negativity, and uncutoff perturbative $1 \to 2$ UV scaling $\sim \alpha_s/|\mathbf{r}^*|^3 \notin L^1(\mathbb{R}^3)$.
2. **Sharp Positive Resolution (Two-Tier EFT Operator Factorization & RG Closure):**
   - **Pure $SU(3)_c$ Wilson-Line Clearance:** Future-pointing lightlike Wilson lines $\mathcal{W}_n$ are strictly cleared of non-factorizable soft/Glauber color entanglement (Collins–Metz contour deformability, exact color-singlet neutrality, 2-gluon color transparency $\mathcal{O}((k^* r_{\mathrm{had}})^2)$, and mass gap $m_{\mathrm{gap}} \ge 2 m_\pi$), with explicit QCD+QED caveats for charged pairs.
   - **Theorem 1A (Unconditional Density-Operator Factorization):** At fixed NREFT matching scale $\Lambda_M \lesssim \Lambda_{\mathrm{had}}$, for all $i \in \{q, \bar{q}, g\}$ and arbitrary hadron spins $(s_1, s_2)$,
     $$\widetilde{D}_1^{h_1 h_2 / i}(z, \mathbf{k}^*; \mu) = \widetilde{D}_{1,(0)}^{h_1 h_2 / i}(z; \mu) \left\{ \mathrm{Tr}\!\left[\hat{\rho}_{12}^{h_1 h_2 / i}(z, \mu; \Lambda_M)\,|\Psi_{\mathbf{k}^*}^{(-)}\rangle\langle\Psi_{\mathbf{k}^*}^{(-)}|\right] + \mathcal{O}\!\left(\epsilon_{\mathrm{femto}}^m\right) \right\},$$
     with explicit gauge-invariant QCD operator constructions, exact $SO(2)$ jet-axis multipole/Wigner-$3j$ expansion, and exact remainder exponent $m$ ($m = 1$ in 3D for distinguishable pairs / fast-spectator triangle; $m = 2$ for identical pairs or $4\pi$ angle averages modulo 3-body FSI).
   - **Theorem 1B (Diagonal Koonin–Pratt Reduction):** Reduces to diagonal Koonin–Pratt form up to $\mathcal{O}(\epsilon_{\mathrm{femto}}^m)$ **if and only if** $\eta_{\mathrm{eff}} = \sqrt{\eta^2 + \xi_{\mathrm{ET}}^2/8} \ll 1$ or $|f(k^*)| \ll R_s$.
   - **Theorem 2 & Operator-Level RG Closure:** Bypasses non-injectivity and Fredholm ill-conditioning of $\mathcal{K}$ by proving direct operator-level multiplicative $\overline{\mathrm{MS}}$ renormalization and **homogeneous timelike DGLAP evolution** at fixed $\mathbf{r}^* \neq \mathbf{0}$, recovers the exact inhomogeneous $1 \to 2$ collinear DiFF splitting term as $|\mathbf{r}^*| \to 0$, derives the RG-invariant observable $S_{12}(\mathbf{r}^*; z_h, Q)$, exact single-jet normalization $\mathcal{N}(P_h; Q)$, a falsifiable leading-order prediction for $\frac{d R_{\mathrm{eff}}^2(z_h, Q)}{d\ln Q^2}$, and exact corollaries for near-side EEC matching, chiral-odd $H_1^\sphericalangle$, and shallow bound-state coalescence.

---

## Repository Contents

### Master Manuscript
- [`FINAL_PROOF_MANUSCRIPT.md`](FINAL_PROOF_MANUSCRIPT.md) — Complete, self-contained publication-grade proof manuscript (1,207 lines, 122 numbered equations).

### Detailed Specialist Modules
- [`01_literature_kinematics.md`](01_literature_kinematics.md) — Literature convention harmonization, exact DHF $\leftrightarrow$ PRF kinematics, Lorentz boost, free-particle/HBT limit, and exact normalization factor $\mathcal{N}(P_h; Q)$.
- [`02_operator_factorization.md`](02_operator_factorization.md) — Gauge-invariant QCD operator construction ($q, \bar{q}, g$), composite-particle LSZ & 4D Bethe–Salpeter/NREFT matching, inclusive spectator decoupling, light-cone-to-PRF equal-time projection, and $SO(2)$ multipole expansion.
- [`03_rg_evolution_observables.md`](03_rg_evolution_observables.md) — $d = 4 - 2\epsilon$ $\overline{\mathrm{MS}}$ operator renormalization, homogeneous timelike DGLAP evolution, $|\mathbf{r}^*| \to 0$ inhomogeneous matching, observable $S_{12}(\mathbf{r}^*; z_h, Q)$, Lednický–Lyuboshitz check, $\frac{d R_{\mathrm{eff}}^2}{d\ln Q^2}$ master formula, and EEC / $H_1^\sphericalangle$ / coalescence corollaries.
- [`04_adversarial_audit.md`](04_adversarial_audit.md) — Independent adversarial obstruction analysis ($\mathcal{W}_n$, $\Delta t^* \neq 0$, quantum coherence $\eta$, short-range unitary scheme ambiguity, Wigner negativity, UV $L^1$ integrability) and full line-by-line peer audit record.

### Symbolic & Numerical Verification Suites
All 3 independent Python verification suites (`SymPy`, `NumPy`, `SciPy`, `mpmath`) pass with exit code `0` (**63/63 checks passed**):
- [`verify_kinematics.py`](verify_kinematics.py) — 7/7 kinematic, Jacobian, boost, phase-space, and spin-$s$ HBT suites.
- [`verify_rg_checks.py`](verify_rg_checks.py) — 51/51 DGLAP, $\overline{\mathrm{MS}}$, Lednický–Lyuboshitz, 3D square-well, 5-flavor $dR_{\mathrm{eff}}^2/d\ln Q^2$, EEC, $H_1^\sphericalangle$, and coalescence checks.
- [`audit_checks.py`](audit_checks.py) — 5/5 adversarial obstruction suites (color algebra, 30-digit `mpmath` 4D $\Delta t^*$ integrals, exact Gaussian coherence $\arcsin\rho_c/\rho_c$, unitary scheme shift, and Wigner negativity).

---

## Running the Verification Suites

```bash
pip install sympy numpy scipy mpmath
python3 verify_kinematics.py
python3 verify_rg_checks.py
python3 audit_checks.py
```
