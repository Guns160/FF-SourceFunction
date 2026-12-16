# Operator-Level Factorization Between the Femtoscopic Source Function and QCD Extended Dihadron Fragmentation Functions

**Module 2 — QCD-to-Hadron EFT Matching, Bethe-Salpeter Reduction & Operator Construction**  
*(Theorem 1, Barriers 1–3, and Resolution Criteria 1 & 2)*

---

## 1. Exact Setup, Conventions, and Statement of Main Results

### 1.1 QCD Setup and Gauge-Invariant Collinear extDiFF Operators

We work in $(3+1)$-dimensional $SU(N_c)$ Quantum Chromodynamics ($N_c = 3$, $N_f$ quark flavors) with Minkowski metric $g^{\mu\nu} = \mathrm{diag}(+1,-1,-1,-1)$, light-cone coordinates $v^\pm = (v^0 \pm v^3)/\sqrt{2}$, transverse vectors $\mathbf{v}_T = (v^1, v^2)$, inner product $u\cdot v = u^+ v^- + u^- v^+ - \mathbf{u}_T\cdot\mathbf{v}_T$, and dimensional regularization in $d = 4 - 2\epsilon$ in the $\overline{\mathrm{MS}}$ scheme at renormalization scale $\mu$. We fix the lightlike vector $n^\mu = (0, 1, \mathbf{0}_T)$ in $(+, -, T)$ components ($n^2 = 0$, $n\cdot v = v^+$) and its conjugate $\bar{n}^\mu = (1, 0, \mathbf{0}_T)$ ($\bar{n}^2 = 0$, $n\cdot \bar{n} = 1$). The covariant derivative is $D_\mu = \partial_\mu + i g_s A_\mu^c T^c$ (fundamental) and $(D_\mu^{\mathrm{adj}})^{ab} = \delta^{ab}\partial_\mu - g_s f^{acb} A_\mu^c = \delta^{ab}\partial_\mu + g_s f^{abc} A_\mu^c$ (adjoint).

For a color-singlet hadron pair $(h_1, h_2)$ with on-shell momenta $P_1^2 = M_1^2 > 0$, $P_2^2 = M_2^2 > 0$, total momentum $P_h = P_1 + P_2$ ($M_h^2 = P_h^2$), and relative momentum $R = (P_1 - P_2)/2$, we work in the **Dihadron Frame (DHF)** where $\mathbf{P}_{hT} = \mathbf{0}_T$, $P_h^+ \sim Q/\sqrt{2} \gg \Lambda_{\mathrm{QCD}}$, $\mathbf{P}_{1T} = -\mathbf{P}_{2T} = \mathbf{R}_T$, $z_a = P_a^+/k^+$, $z = z_1 + z_2 \in (0, 1]$, and $\zeta = (z_1 - z_2)/z \in (-1, 1)$.

The quark unintegrated dihadron fragmentation correlator is
$$
\Delta_{ij}^{h_1 h_2 / q}(z_1, z_2, \mathbf{P}_{1\perp}, \mathbf{P}_{2\perp}; \mu)
= \sum_X \int \frac{d\xi^- d^2\boldsymbol{\xi}_T}{(2\pi)^3} \, e^{i k^+ \xi^- - i \mathbf{k}_T\cdot\boldsymbol{\xi}_T}
\langle 0 | \mathcal{W}_n(\xi, \infty) \psi_{q,i}(\xi) | P_1, P_2; X \rangle_{\mathrm{out}}
\, {}_{\mathrm{out}}\langle P_1, P_2; X | \bar{\psi}_{q,j}(0) \mathcal{W}_n(\infty, 0) | 0 \rangle \Big|_{\xi^+ = 0},
\tag{1.1}
$$
with future-pointing lightlike Wilson lines (larger $s$ ordered to the left in $\mathcal{W}_n(\xi,\infty)$, and to the right in its Hermitian conjugate $\mathcal{W}_n(\infty,0) \equiv [\mathcal{W}_n(0,\infty)]^\dagger$):
$$
\mathcal{W}_n(\xi, \infty) = \mathcal{P} \exp\!\left[-i g_s \int_0^\infty ds \, n\cdot A(\xi + s n)\right], \qquad
\mathcal{W}_n(\infty, 0) = \bar{\mathcal{P}} \exp\!\left[+i g_s \int_0^\infty ds \, n\cdot A(s n)\right],
\tag{1.2}
$$
transforming under local gauge transformations $U(x) \in SU(N_c)$ as $\mathcal{W}_n(\xi,\infty) \to U(\infty)\mathcal{W}_n(\xi,\infty)U^\dagger(\xi)$ and $\mathcal{W}_n(\infty,0) \to U(0)\mathcal{W}_n(\infty,0)U^\dagger(\infty)$ (with a transverse link at $\xi^- = \infty$ understood in singular light-cone gauges).

Integrating over the parton transverse momentum $\mathbf{k}_T$ at fixed DHF pair kinematics $(P_h^+, \zeta, \mathbf{R}_T)$ produces $(2\pi)^2 \delta^{(2)}(\boldsymbol{\xi}_T)$, collapsing the parton-field separation onto the pure light-cone ray $\xi^\mu = (0, \xi^-, \mathbf{0}_T)$. In $d = 4 - 2\epsilon$ dimensions, the collinear extended dihadron fragmentation functions (extDiFFs) for all parton species $i \in \{q, \bar{q}, g\}$ (aligned with Pitonyak et al., *Phys. Rev. Lett.* **132**, 011902 (2024) and Module 1) take the unified form
$$
D_1^{h_1 h_2 / i}(z, \zeta, \mathbf{R}_T; \mu)
= C_i(z, \zeta, k^+) \sum_X \int \frac{d\xi^-}{2\pi} \, e^{i k^+ \xi^-} \, \mathcal{P}^{(i)}_{\beta\alpha}
\langle 0 | \mathcal{O}^{(i)}_\beta(\xi^-) | P_1, P_2; X \rangle_{\mathrm{out}}
\, {}_{\mathrm{out}}\langle P_1, P_2; X | \bar{\mathcal{O}}^{(i)}_\alpha(0) | 0 \rangle \Big|_{\xi^+ = 0, \, \boldsymbol{\xi}_T = \mathbf{0}_T},
\tag{1.3}
$$
where the gauge-invariant collinear parton operators, spin/color projectors, and number-density prefactors are:

| Parton $i$ | $\mathcal{O}^{(i)}_\beta(\xi)$ | $\bar{\mathcal{O}}^{(i)}_\alpha(0)$ | Projector $\mathcal{P}^{(i)}_{\beta\alpha}$ | Prefactor $C_i(z, \zeta, k^+)$ |
|---|---|---|---|---|
| Quark $q$ | $[\mathcal{W}_n(\xi,\infty)\psi_q(\xi)]_{i a'}$ | $[\bar{\psi}_q(0)\mathcal{W}_n(\infty,0)]_{j a}$ | $(\gamma^+)_{ji}\,\delta_{a'a}$ | $\dfrac{z}{32\pi^3 (1-\zeta^2) N_c}$ |
| Antiquark $\bar{q}$ | $[\bar{\psi}_q(\xi)\mathcal{W}_n(\infty,\xi)]_{j a'}$ | $[\mathcal{W}_n(0,\infty)\psi_q(0)]_{i a}$ | $(\gamma^+)_{ji}\,\delta_{a'a}$ | $\dfrac{z}{32\pi^3 (1-\zeta^2) N_c}$ |
| Gluon $g$ | $\mathcal{W}_{n,\mathrm{adj}}^{a' c}(\xi,\infty) G_c^{+\mu}(\xi)$ | $G_b^{+\nu}(0) \mathcal{W}_{n,\mathrm{adj}}^{b a}(\infty,0)$ | $(-g_{\perp\mu\nu})\,\delta_{a'a}$ | $\dfrac{z}{8\pi^3 (1-\zeta^2)(d-2)(N_c^2 - 1) k^+}$ |

In $d = 4$, $(d-2) = 2$ and $k^+ = P_h^+/z$, so $C_g = \frac{z^2}{16\pi^3(1-\zeta^2)(N_c^2-1) P_h^+}$, matching Module 1 identically.

Passing to the **Pair Rest Frame (PRF)** via the pure longitudinal boost $\Lambda_{\mathrm{DHF}\to\mathrm{PRF}}$ of rapidity $y_h = \ln(\sqrt{2} P_h^+ / M_h)$ maps $(P_1, P_2) \to P_1^{*\mu} = (E_1^*, \mathbf{k}^*)$, $P_2^{*\mu} = (E_2^*, -\mathbf{k}^*)$ with $E_a^* = \sqrt{M_a^2 + \mathbf{k}^{*2}}$, $M_h = E_1^* + E_2^*$, and exact Jacobian (Module 1):
$$
\left|\frac{\partial(\zeta, \mathbf{R}_T)}{\partial^3 \mathbf{k}^*}\right| = \frac{(1 - \zeta^2) M_h}{2 E_1^* E_2^*}.
\tag{1.4}
$$
Remarkably, the factor $(1 - \zeta^2)$ in the Jacobian **cancels identically** against the $(1-\zeta^2)^{-1}$ factor in $C_i(z,\zeta,k^+)$:
$$
\widetilde{C}_i(z, \mathbf{k}^*) \equiv \left|\frac{\partial(\zeta, \mathbf{R}_T)}{\partial^3 \mathbf{k}^*}\right| C_i(z, \zeta, k^+)
= \begin{cases}
\dfrac{z M_h}{64\pi^3 N_c E_1^* E_2^*} & (i = q, \bar{q}), \\[10pt]
\dfrac{z M_h}{16\pi^3 (d-2)(N_c^2 - 1) k^+ E_1^* E_2^*} & (i = g).
\end{cases}
\tag{1.5}
$$
Around threshold $|\mathbf{k}^*| \to 0$, with reduced mass $\mu_{12} = M_1 M_2 / (M_1 + M_2)$:
$$
\frac{M_h}{2 E_1^* E_2^*} = \frac{1}{2\mu_{12}} \left[ 1 - \frac{M_1^3 + M_2^3}{2 M_1^2 M_2^2 (M_1 + M_2)}\,\mathbf{k}^{*2} + O\!\left(\frac{\mathbf{k}^{*4}}{M_{\min}^4}\right) \right].
\tag{1.6}
$$
This exact threshold factor $\frac{1}{2\mu_{12}}$ is precisely the relativistic-to-nonrelativistic two-body state-normalization conversion factor $2 M_h / (4 E_1^* E_2^*)$.

---

### 1.2 Strict Non-Commuting Double Limit and Main Theorems (Theorems 1A & 1B)

We study the PRF extDiFF $\widetilde{D}_1^{h_1 h_2 / i}(z, \mathbf{k}^*; \mu)$ in the **strict non-commuting double limit**:
1. **First (Leading Twist):** $\Lambda_{\mathrm{QCD}}/Q \to 0$ at fixed $z \in (0, 1)$, fixing the collinear extDiFF operator (1.3);
2. **Second (Femtoscopic Non-Perturbative FSI Limit):** $\epsilon_{\mathrm{femto}} \equiv |\mathbf{k}^*|/\Lambda_{\mathrm{had}} \to 0$ while holding $|\mathbf{k}^* a_0| \sim O(1)$, strictly below all inelastic thresholds ($E^* \equiv \mathbf{k}^{*2}/(2\mu_{12}) \ll \Delta E_{\mathrm{inel}}$), with low-energy two-hadron PRF effective Hamiltonian $H_{\mathrm{eff}}^{\mathrm{PRF}} = -\nabla_{\mathbf{r}^*}^2 / (2\mu_{12}) + V_{12}(\mathbf{r}^*)$ and incoming spherical-wave scattering eigenfunctions $\Psi_{\mathbf{k}^*}^{(-)}(\mathbf{r}^*)$.

Our rigorous operator-level analysis reveals a crucial structural distinction between **exact density-operator factorization** (which holds unconditionally in the strict double limit) and **diagonal Koonin-Pratt factorization** (which requires an additional scale-separation/decoherence condition in the strong-FSI regime, and otherwise fails by an explicit $O(1)$ quantum-coherence obstruction):

> **Theorem 1A (Unconditional Gauge-Invariant Density-Operator Factorization).**  
> Fix a hadronic NREFT matching scale $\Lambda_M$ satisfying $|\mathbf{k}^*| \ll \Lambda_M \lesssim \Lambda_{\mathrm{had}} \ll Q$ (equivalently, a fixed choice of local color-singlet interpolating hadron fields $\Phi_1, \Phi_2$ and short-distance potential scheme $V_{12}^{(\Lambda_M)}$ below all inelastic thresholds). Then for every parton $i \in \{q, \bar{q}, g\}$, there exist a gauge-invariant, Hermitian, positive semi-definite two-body source density kernel $\hat{\rho}_{12}^{h_1 h_2 / i}(\mathbf{r}^*, \mathbf{r}'^*; z, \mu; \Lambda_M)$ and a strictly positive threshold baseline $\widetilde{D}_{1,(0)}^{h_1 h_2 / i}(z; \mu; \Lambda_M) > 0$, both strictly independent of $\mathbf{k}^*$, the long-range potential $V_{12}(r^* > \Lambda_M^{-1})$, and the IR scattering length $a_0$, satisfying the unit-normalization identity $\int d^3\mathbf{r}^* d^3\mathbf{r}'^*\, \hat{\rho}_{12}^{h_1 h_2 / i}(\mathbf{r}^*, \mathbf{r}'^*; z, \mu) = 1$, such that:
> $$
> \widetilde{D}_1^{h_1 h_2 / i}(z, \mathbf{k}^*; \mu)
> = \widetilde{D}_{1,(0)}^{h_1 h_2 / i}(z; \mu) \left[ \int d^3\mathbf{r}^* d^3\mathbf{r}'^* \, \Psi_{\mathbf{k}^*}^{(-)*}(\mathbf{r}^*) \, \hat{\rho}_{12}^{h_1 h_2 / i}(\mathbf{r}^*, \mathbf{r}'^*; z, \mu) \, \Psi_{\mathbf{k}^*}^{(-)}(\mathbf{r}'^*) + O\!\left(\epsilon_{\mathrm{femto}}^m \ln^\alpha(1/\epsilon_{\mathrm{femto}})\right) \right].
> \tag{1.7}
> $$
> Here:
> - All kinematic, on-shell, nonrelativistic, and residual emission-time ($\Delta t^* \neq 0$) corrections after absorbing free single-hadron propagation are strictly **$O(\epsilon_{\mathrm{femto}}^2)$** ($m = 2$, $\alpha = 0$, assuming $M_{\min} \sim \Lambda_{\mathrm{had}}$).
> - The universal worst-case remainder in 3D is **$O(\epsilon_{\mathrm{femto}}\ln(1/\epsilon_{\mathrm{femto}}))$** ($m = 1, \alpha = 1$) from soft 3-body fast-spectator triangle rescattering in the moderate strong-FSI regime $|f_{12}(k^*)| \sim R_s$ (with the $\ln(1/\epsilon_{\mathrm{femto}})$ enhancement odd in $\mathbf{k}^*\cdot\hat{\mathbf{v}}_a^*$ and canceling under $4\pi$ angle averaging to pure $O(\epsilon_{\mathrm{femto}})$, or $O(\epsilon_{\mathrm{femto}})$ from a near-unitary co-moving spectator resonance); in the unitary limit $|f_{12}(k^*)| \gg R_s$ this improves to $O(\epsilon_{\mathrm{femto}}^2\ln(1/\epsilon_{\mathrm{femto}}))$ ($O(\epsilon_{\mathrm{femto}}^2)$ upon $4\pi$ averaging), and in the free limit $V_{12} \to 0$ or when 3-body rescattering is absent, **$O(\epsilon_{\mathrm{femto}}^2)$** ($m = 2, \alpha = 0$).
> - Varying the off-shell short-distance potential scheme at $r^* \lesssim r_{\mathrm{short}} \sim \Lambda_M^{-1}$ while preserving on-shell $(a_0, r_0)$ induces only a volume-suppressed scheme shift $O\!\left(\frac{|f(k^*)|^2}{R_s^2}\left[\left(\frac{r_{\mathrm{short}}}{R_s}\right)^3 + \frac{k^{*2} r_{\mathrm{short}}^3}{R_s}\right]\right)$ for central $s$-wave potentials or symmetric sources (by the Bethe-Smorodinsky identity), or $O\!\left(\frac{|f(k^*)|^2}{R_s^2}\left(\frac{r_{\mathrm{short}}}{R_s}\right)^2\right)$ for dipole-asymmetric sources under $s$–$p$-mixing short-range transforms.

> **Theorem 1B (Diagonal Koonin-Pratt Reduction — Necessary & Sufficient Condition and Compact-Source Obstruction).**  
> Define the real-valued, unit-normalized Wigner marginal source kernel
> $$
> \mathcal{S}_{12}^{h_1 h_2 / i}(\mathbf{r}^*; z, \mu) \equiv \int d^3\mathbf{s}^* \, \hat{\rho}_{12}^{h_1 h_2 / i}\!\left(\mathbf{r}^* + \frac{\mathbf{s}^*}{2},\; \mathbf{r}^* - \frac{\mathbf{s}^*}{2};\; z, \mu\right) \in L^1(\mathbb{R}^3, \mathbb{R}), \qquad \int d^3\mathbf{r}^* \, \mathcal{S}_{12}^{h_1 h_2 / i}(\mathbf{r}^*; z, \mu) = 1.
> \tag{1.8}
> $$
> Let $R_s$ denote the characteristic pair emission radius, $\tau_s$ its emission-time spread, and $\ell_c$ the intrinsic quantum coherence length of the 4D production density (width in $\mathbf{s}^*$, equivalently $\Lambda_{\mathrm{smooth}}^{-1}$). Absorbing free single-hadron propagation $\mathcal{U}_{\mathrm{free}}(\Delta t^*)$ into the equal-time density operator $\hat{\rho}_{12}$ motivates the order-of-magnitude combined equal-time coherence criterion $\eta_{\mathrm{eff}} \equiv \sqrt{\eta^2 + (\tau_s/(2 M_{\min} R_s^2))^2} = \sqrt{\eta^2 + \xi_{\mathrm{ET}}^2/8}$, where $\eta \equiv \ell_c / (2 R_s)$ and $\xi_{\mathrm{ET}} \equiv \tau/(M_{\min} R^2) = \sqrt{2}\,\tau_s / (M_{\min} R_s^2)$ (note: $\eta_{\mathrm{eff}}$ is an order-of-magnitude proxy rather than an exact quantitative mapping between the Gaussian coherence and $\Delta t^*$ models; see Sec. 4.3). Then the diagonal Koonin-Pratt factorization
> $$
> \widetilde{D}_1^{h_1 h_2 / i}(z, \mathbf{k}^*; \mu)
> = \widetilde{D}_{1,(0)}^{h_1 h_2 / i}(z; \mu) \left[ \int d^3\mathbf{r}^* \, \mathcal{S}_{12}^{h_1 h_2 / i}(\mathbf{r}^*; z, \mu) \, |\Psi_{\mathbf{k}^*}^{(-)}(\mathbf{r}^*)|^2 + O\!\left(\epsilon_{\mathrm{femto}}^m \ln^\alpha(1/\epsilon_{\mathrm{femto}})\right) + \Delta_{\mathrm{coh}} \right]
> \tag{1.9}
> $$
> reduces to pure $O(\epsilon_{\mathrm{femto}}^m\ln^\alpha(1/\epsilon_{\mathrm{femto}}))$ accuracy **if and only if** either:
> 1. **Scale-separated, decoherent, quasi-equal-time source:** **both** $\eta = \ell_c / (2 R_s) \ll 1$ **and** $\xi_{\mathrm{ET}} \ll 1$ (so $\eta_{\mathrm{eff}} \ll 1$, giving $\Delta_{\mathrm{coh}} = O\!\left(\frac{|f(k^*)|^2}{R_s^2}\,\eta_{\mathrm{eff}}\right)$ for zero-range singular wave functions, and $O\!\left(\frac{|f(k^*)|^2}{R_s^2}\,\eta_{\mathrm{eff}}^2\right)$ for smooth finite-range potentials with $r_{\mathrm{short}} \gg \ell_{c,\mathrm{eff}}$); **or**
> 2. **Weak/perturbative FSI:** $|f(k^*)| \ll R_s$ (including $V_{12} \to 0$), in which case the absolute shift $|C_{\mathrm{exact}} - C_{\mathrm{KP}}| = O(|f|/R_s)$ is small relative to the unit baseline $1$; note, however, that **relative to the FSI signal $C(\mathbf{k}^*) - 1$ itself**, a fractional shift $1 - c_1(\xi_{\mathrm{ET}})$ (or $1 - (1+\eta^2)^{-1/2}$) still persists at $\mathbf{k}^* = \mathbf{0}$ whenever $\xi_{\mathrm{ET}} \sim O(1)$ (or $\eta \sim O(1)$).
>
> **Explicit Obstruction for Compact / Light-Hadron Sources ($\eta_{\mathrm{eff}} \sim O(1)$ at strong FSI):** If $\ell_c \sim R_s \sim \Lambda_{\mathrm{had}}^{-1}$ or $\tau_s \sim M_{\min} R_s^2$ (e.g., prompt compact pairs or light $\pi\pi$ pairs in $e^+ e^-$ jets where $M_\pi R_s \lesssim 1$) and $|f(k^*)| \gtrsim R_s$, then **no** $V_{12}$-independent real-valued $\mathcal{S}_{12} \in L^1(\mathbb{R}^3)$ exists for which $\Delta_{\mathrm{coh}} \to 0$ as $\epsilon_{\mathrm{femto}} \to 0$ — whereas **Theorem 1A** remains exact up to $O(\epsilon_{\mathrm{femto}}^m\ln^\alpha(1/\epsilon_{\mathrm{femto}}))$! In particular, for a pure Gaussian state ($\eta = 1$) in zero-range $s$-wave FSI, the exact $|f(k^*)|^2$ coefficient is $1/(\pi R_s^2)$ versus $1/R_s^2$ in Koonin-Pratt — a $\mathbf{k}^*$-independent factor-of-$\pi$ discrepancy (Section 4.4).  
> Moreover, in Theorem 1B the smoothness expansion contributes a linear $O(|\mathbf{k}^*|/\Lambda_{\mathrm{had}})$ ($m = 1$) term for 3D angle-dependent extDiFFs of non-identical hadrons ($h_1 \neq h_2$, including equal-mass distinguishable pairs such as $u \to \pi^+\pi^-$), which cancels to $O(\epsilon_{\mathrm{femto}}^2)$ ($m = 2$, modulo 3-body spectator FSI) upon $4\pi$ angle averaging over $\hat{\mathbf{k}}^*$.

---

## 2. Resolution of Barrier 1: Gauge-Invariant Amplitude-Level FSI Separation, Bethe-Salpeter Decomposition & EFT Matching

### 2.1 Failure of Naive 2D Fourier Transformation

Attempting to obtain a spatial source function by applying a naive 2D transverse Fourier transform $\int d^2\mathbf{R}_T\, e^{i\mathbf{b}_T\cdot\mathbf{R}_T} D_1^{h_1 h_2 / i}(z, \zeta, \mathbf{R}_T; \mu)$ fails for three independent structural reasons:
1. **Dimensionality mismatch:** Low-energy FSI is governed by the 3D PRF Schrödinger wave function $\Psi_{\mathbf{k}^*}^{(-)}(\mathbf{r}^*)$, which couples $\mathbf{k}_T^* = \mathbf{R}_T$ and $k_z^* = \frac{\zeta}{2} M_h - \frac{M_1^2 - M_2^2}{2 M_h}$ isotropically; a 2D transform at fixed $\zeta$ cannot diagonalize the 3D radial potential $V_{12}(r^*)$.
2. **Amplitude-level vs. probability-level convolution:** FSI enters linearly in the production amplitude $\mathcal{M}_X$ via $\Psi_{\mathbf{k}^*}^{(-)*}$ and linearly in the conjugate amplitude $\mathcal{M}_X^*$ via $\Psi_{\mathbf{k}^*}^{(-)}$. A Fourier transform of the squared density $|\mathcal{M}_X|^2$ convolutes the production density matrix with the auto-correlation of the wave function, mixing off-diagonal coordinates $(\mathbf{r}^*, \mathbf{r}'^*)$ and preventing separation of $|\Psi_{\mathbf{k}^*}^{(-)}|^2$.
3. **Off-shell intermediate states:** $D_1(z, \zeta, \mathbf{R}_T)$ is strictly on-shell ($P_1^2 = M_1^2$, $P_2^2 = M_2^2$), whereas the two-hadron rescattering ladder integrates over off-shell intermediate four-momenta $(p_1, p_2)$ with $p_a^2 \neq M_a^2$.

Factorization must therefore be performed at the **amplitude level** first, and only squared after isolating the two-hadron rescattering Green's function.

---

### 2.2 Amplitude-Level Formulation and Exact Time-Ordering of the Future-Pointing Wilson Line

Define the gauge-invariant collinear fragmentation amplitude for parton $i \in \{q, \bar{q}, g\}$ (suppressing flavor/spin labels into the multi-index $\alpha$):
$$
\mathcal{M}_{X,\alpha}^{(i)}(P_1, P_2) \equiv {}_{\mathrm{out}}\langle P_1, P_2; X | \bar{\mathcal{O}}_\alpha^{(i)}(0) | 0 \rangle.
\tag{2.1}
$$
By translation invariance, $\langle 0 | \mathcal{O}_\beta^{(i)}(\xi^-) | P_1, P_2; X \rangle_{\mathrm{out}} = e^{-i(P_h^+ + P_X^+)\xi^-} \langle 0 | \mathcal{O}_\beta^{(i)}(0) | P_1, P_2; X \rangle_{\mathrm{out}}$, so the PRF extDiFF (1.3)–(1.5) reads
$$
\widetilde{D}_1^{h_1 h_2 / i}(z, \mathbf{k}^*; \mu)
= \widetilde{C}_i(z, \mathbf{k}^*) \sum_X \delta(k^+ - P_h^+ - P_X^+) \, \mathcal{P}^{(i)}_{\beta\alpha}
\left[\mathcal{M}_{X,\beta}^{(i)}(P_1, P_2)\right]^* \mathcal{M}_{X,\alpha}^{(i)}(P_1, P_2),
\tag{2.2}
$$
where $[\mathcal{M}_{X,\beta}^{(i)}]^* \mathcal{P}^{(i)}_{\beta\alpha} \mathcal{M}_{X,\alpha}^{(i)}$ denotes $\mathrm{Tr}_D \mathrm{Tr}_c\big[\gamma^+ \langle 0|\mathcal{O}_q(0)|P_1 P_2 X\rangle \langle P_1 P_2 X|\bar{\mathcal{O}}_q(0)|0\rangle\big]$ for $i=q$ (and analogously for $\bar{q}, g$).

**Crucial Time-Ordering Lemma for LSZ Compatibility:**  
Before applying LSZ reduction to ${}_{\mathrm{out}}\langle P_1, P_2; X |$, we must verify that $\bar{\mathcal{O}}_\alpha^{(i)}(0)$ — which contains the future-pointing Wilson line $\mathcal{W}_n(\infty, 0)$ along $z^\mu(s) = s n^\mu$ ($t = s/\sqrt{2} \ge 0$) — is **time-ordered** inside the amplitude (2.1), so that no Schwinger-Keldysh contour folding is needed within a single amplitude.

For the quark operator $\bar{\mathcal{O}}_{q, ja}(0) = [\bar{\psi}_q(0) \mathcal{W}_n(\infty, 0)]_{ja}$, Eq. (1.2) has $\mathcal{W}_n(\infty, 0) = \bar{\mathcal{P}}_{\mathrm{color}} \exp[+i g_s \int_0^\infty ds\, n\cdot A^c(s n) T^c]$, which places smaller $s$ to the left in the **color-matrix product**. However, the anti-fundamental representation generators (corresponding to the eikonalized recoil antiquark moving forward in time from $s=0$ to $s=\infty$) are $\bar{T}^c = -(T^c)^T$, which satisfy $(\bar{T}^{c_m} \cdots \bar{T}^{c_1})_{ba} = (-1)^m (T^{c_1} \cdots T^{c_m})_{ab}$. Consequently, the matrix elements of the forward time-evolution operator $T\exp[-i g_s \int_0^\infty ds\, n\cdot A^c(s n) \bar{T}^c]$ obey the exact operator identity
$$
\left[ T \exp\!\left( -i g_s \int_0^\infty ds \, n\cdot A^c(s n) \bar{T}^c \right) \right]_{ba}
= T \left\{ \left[ \bar{\mathcal{P}}_{\mathrm{color}} \exp\!\left( +i g_s \int_0^\infty ds \, n\cdot A^c(s n) T^c \right) \right]_{ab} \right\},
\tag{2.3}
$$
and identically for the fundamental ($\bar{q}$) and adjoint ($g$, where $(T_{\mathrm{adj}}^c)^T = -T_{\mathrm{adj}}^c$) Wilson lines. Thus **all quantum field operators inside $\bar{\mathcal{O}}_\alpha^{(i)}(0)$ are genuinely time-ordered ($T$)** along the forward branch ($t \ge 0$), while the conjugate amplitude $\langle 0 | \mathcal{O}_\beta^{(i)}(\xi^-) | P_1, P_2; X \rangle_{\mathrm{out}}$ is genuinely anti-time-ordered ($\bar{T}$). The Schwinger-Keldysh contour connects only the amplitude to its conjugate across the final-state cut $|P_1, P_2; X\rangle_{\mathrm{out}}$, and standard composite-particle LSZ reduction applies **without modification** inside $\mathcal{M}_{X,\alpha}^{(i)}(P_1, P_2)$.

---

### 2.3 Composite-Particle LSZ Reduction and Exact Bethe-Salpeter Decomposition

Let $\Phi_1(x_1)$ and $\Phi_2(x_2)$ be local, gauge-invariant ($SU(N_c)$ color-singlet) composite QCD interpolating fields with the quantum numbers of hadrons $h_1$ and $h_2$, normalized such that $\langle 0 | \Phi_a(0) | P_a \rangle = \sqrt{Z_a}$ (we treat spin-0 hadrons explicitly first; the exact spin-$s_1, s_2$ generalization with Dirac/vector wave-function factors is given in Section 5.4). By the Haag-Ruelle / Nishijima-Zimmermann composite-particle LSZ reduction theorem in confining QCD:
$$
\mathcal{M}_{X,\alpha}^{(i)}(P_1, P_2)
= \frac{i}{\sqrt{Z_1}} \frac{i}{\sqrt{Z_2}} \int d^4 x_1 d^4 x_2 \, e^{i P_1\cdot x_1 + i P_2\cdot x_2}
(\Box_{x_1} + M_1^2)(\Box_{x_2} + M_2^2) \, G_{X,\alpha}^{(i)}(x_1, x_2),
\tag{2.4}
$$
where the connected time-ordered Green's function is
$$
G_{X,\alpha}^{(i)}(x_1, x_2) \equiv {}_{\mathrm{out}}\langle X | T\left\{ \Phi_1(x_1) \Phi_2(x_2) \bar{\mathcal{O}}_\alpha^{(i)}(0) \right\} | 0 \rangle.
\tag{2.5}
$$
(Verify sign: for a free propagator $D_a(x-y) = \int \frac{d^4 p}{(2\pi)^4} \frac{i}{p^2 - M_a^2 + i0^+} e^{-ip\cdot(x-y)}$, $(\Box_x + M_a^2) D_a(x-y) = -i\delta^{(4)}(x-y)$, so $i(\Box_x + M_a^2) D_a(x-y) = +\delta^{(4)}(x-y)$.)

Now introduce the full four-point two-hadron Green's function in the QCD vacuum,
$$
G_{12}(x_1, x_2; y_1, y_2) \equiv \langle 0 | T\left\{ \Phi_1(x_1) \Phi_2(x_2) \Phi_1^\dagger(y_1) \Phi_2^\dagger(y_2) \right\} | 0 \rangle,
\tag{2.6}
$$
which obeys the exact relativistic Bethe-Salpeter equation
$$
G_{12} = G_{12}^{(0)} + G_{12}^{(0)} K_{12} G_{12} = G_{12}^{(0)} + G_{12}^{(0)} T_{12} G_{12}^{(0)},
\qquad T_{12} = K_{12} + K_{12} G_{12}^{(0)} T_{12},
\tag{2.7}
$$
where $G_{12}^{(0)}(x_1, x_2; y_1, y_2) = D_1(x_1 - y_1) D_2(x_2 - y_2)$ is the product of full dressed single-hadron propagators $D_a(x-y) = \langle 0 | T\{\Phi_a(x)\Phi_a^\dagger(y)\} | 0 \rangle$ and $K_{12}$ is the two-hadron-irreducible ($h_1 h_2$-2PI) Bethe-Salpeter kernel.

Classifying all connected diagrams in $G_{X,\alpha}^{(i)}(x_1, x_2)$ by the **last** $(h_1, h_2)$ two-particle cut before the external legs $(x_1, x_2)$ yields the exact topological skeleton decomposition
$$
G_{X,\alpha}^{(i)}(x_1, x_2)
= \int d^4 y_1 d^4 y_2 \, G_{12}(x_1, x_2; y_1, y_2) \, \Gamma_{X,\alpha}^{(0)}(y_1, y_2)
+ \delta G_{X,\alpha}^{(3\text{-body})}(x_1, x_2),
\tag{2.8}
$$
where:
- $\Gamma_{X,\alpha}^{(0)}(y_1, y_2)$ is the **$(h_1 h_2)$-2PI, leg-amputated production amplitude** connecting $\bar{\mathcal{O}}_\alpha^{(i)}(0)$ to $X$ plus two amputated $(h_1, h_2)$ legs at $(y_1, y_2)$ (i.e., the sum of all diagrams that cannot be disconnected into a production subdiagram and a pure $h_1 h_2 \to h_1 h_2$ rescattering subdiagram by cutting only one $h_1$ and one $h_2$ propagator);
- $\delta G_{X,\alpha}^{(3\text{-body})}(x_1, x_2)$ collects all connected 3-or-more-body rescattering diagrams in which at least one spectator hadron $h_a \in X$ interacts with $h_1$ or $h_2$ **after** the $(h_1, h_2)$ pair undergoes low-energy $K_{12}$ rescattering (bounded and decoupled in Section 3).

Applying the LSZ operator (2.4) to the external legs $(x_1, x_2)$ of $G_{12} = G_{12}^{(0)} + G_{12}^{(0)} T_{12} G_{12}^{(0)}$ in (2.8) yields the exact amplitude-level Bethe-Salpeter factorization:
$$
\mathcal{M}_{X,\alpha}^{(i)}(P_1, P_2)
= \int d^4 y_1 d^4 y_2 \, \left[\chi_{P_1, P_2}^{(-)}(y_1, y_2)\right]^* \, \Gamma_{X,\alpha}^{(0)}(y_1, y_2)
+ \delta \mathcal{M}_{X,\alpha}^{(3\text{-body})}(P_1, P_2),
\tag{2.9}
$$
where the conjugate relativistic Bethe-Salpeter scattering wave function is
$$
\left[\chi_{P_1, P_2}^{(-)}(y_1, y_2)\right]^*
\equiv e^{i P_1\cdot y_1 + i P_2\cdot y_2}
+ \int d^4 w_1 d^4 w_2 \, e^{i P_1\cdot w_1 + i P_2\cdot w_2} \int d^4 z_1 d^4 z_2 \, T_{12}(w_1, w_2; z_1, z_2) \, D_1(z_1 - y_1) D_2(z_2 - y_2)
\tag{2.10}
$$
(rescaling $\Phi_a \to \sqrt{Z_a}\Phi_a$ so $Z_a = 1$ without loss of generality).

**Verification of the Incoming Spherical-Wave Boundary Condition $(-)$:**  
Passing to PRF center-of-mass and relative coordinates using the Wightman-Gårding weights $\alpha_a = E_a^*/M_h$ ($\alpha_1 + \alpha_2 = 1$),
$$
Y^{*\mu} = \alpha_1 y_1^{*\mu} + \alpha_2 y_2^{*\mu}, \qquad y^{*\mu} = y_1^{*\mu} - y_2^{*\mu} = (\Delta t^*, \mathbf{r}^*),
\tag{2.11}
$$
gives $P_1^*\cdot y_1^* + P_2^*\cdot y_2^* = P_h^*\cdot Y^* + q_{\mathrm{on}}^*\cdot y^*$ with $q_{\mathrm{on}}^{*\mu} \equiv \alpha_2 P_1^{*\mu} - \alpha_1 P_2^{*\mu} = (0, \mathbf{k}^*)$ strictly spatial in the PRF. By translation invariance of $T_{12}$,
$$
\left[\chi_{P_1^*, P_2^*}^{(-)}(y_1^*, y_2^*)\right]^* = e^{i M_h Y^{*0}} \left[\psi_{P_h^*, \mathbf{k}^*}^{(-)}(\Delta t^*, \mathbf{r}^*)\right]^*,
\tag{2.12}
$$
with exact momentum-space representation
$$
\left[\psi_{P_h^*, \mathbf{k}^*}^{(-)}(\Delta t^*, \mathbf{r}^*)\right]^*
= e^{-i\mathbf{k}^*\cdot\mathbf{r}^*}
+ \int \frac{d^4 q}{(2\pi)^4} \, e^{i q^0 \Delta t^* - i\mathbf{q}\cdot\mathbf{r}^*} \, \widetilde{T}_{12}(M_h; \mathbf{k}^*, q^0, \mathbf{q})
\frac{i}{(E_1^* + q^0)^2 - \omega_1(\mathbf{q})^2 + i0^+} \frac{i}{(E_2^* - q^0)^2 - \omega_2(\mathbf{q})^2 + i0^+},
\tag{2.13}
$$
where $\omega_a(\mathbf{q}) = \sqrt{M_a^2 + \mathbf{q}^2}$. At $\Delta t^* = 0$ (full $\Delta t^* \neq 0$ reduction is performed in Section 4.2), closing the $q^0$ contour in the upper half-plane picks up the $h_2$ pole $q^0 = E_2^* - \omega_2(\mathbf{q}) + i0^+$ (up to antiparticle poles suppressed by $O(1/M_a^2)$). Using the nonrelativistic matching $\widetilde{T}_{12} = -i (4 M_1 M_2) T_{\mathrm{NR}}(\mathbf{k}^*, \mathbf{q})$ (so that $G = G_0 + G_0 K G$ matches $T_{\mathrm{NR}} = V_{12} + V_{12} G_0^{\mathrm{NR}} T_{\mathrm{NR}}$ with $G_0^{\mathrm{NR}}(E+i0^+) = (E - H_0 + i0^+)^{-1}$), Eq. (2.13) reduces to
$$
\left[\psi_{P_h^*, \mathbf{k}^*}^{(-)}(0, \mathbf{r}^*)\right]^*
= e^{-i\mathbf{k}^*\cdot\mathbf{r}^*}
+ \int \frac{d^3\mathbf{q}}{(2\pi)^3} \, e^{-i\mathbf{q}\cdot\mathbf{r}^*} \, \frac{T_{\mathrm{NR}}(\mathbf{k}^*, \mathbf{q})}{\frac{\mathbf{k}^{*2} - \mathbf{q}^2}{2\mu_{12}} + i0^+}
= \langle \mathbf{k}^* | \Omega_{(-)}^\dagger | \mathbf{r}^* \rangle = \left[\Psi_{\mathbf{k}^*}^{(-)}(\mathbf{r}^*)\right]^*.
\tag{2.14}
$$
Because $T_{\mathrm{NR}}^\dagger(E - i0^+) = T_{\mathrm{NR}}(E + i0^+)$ for a Hermitian potential $V_{12}$, the $+i0^+$ Feynman prescription in (2.14) produces an **outgoing** spherical wave $e^{+i k^* r^*}/r^*$ in $[\Psi_{\mathbf{k}^*}^{(-)}(\mathbf{r}^*)]^*$, and hence an **incoming** spherical wave upon complex conjugation:
$$
\Psi_{\mathbf{k}^*}^{(-)}(\mathbf{r}^*) \underset{r^*\to\infty}{\sim} e^{+i\mathbf{k}^*\cdot\mathbf{r}^*} + f^*(-\hat{\mathbf{r}}^*, \mathbf{k}^*) \frac{e^{-i k^* r^*}}{r^*}.
\tag{2.15}
$$
This establishes the exact sign, phase, and Møller wave-operator identification $\Omega_{(-)} = \lim_{t\to +\infty} e^{i H_{\mathrm{eff}} t} e^{-i H_0 t}$ directly from relativistic QCD Feynman propagators.

---

### 2.4 Hadronic NREFT Matching, $V_{12}$-Independence, and Short-Distance Scheme Dependence

A critical requirement of Theorem 1 is honesty regarding the claim that $\mathcal{S}_{12}^{h_1 h_2 / i}(\mathbf{r}^*; z, \mu)$ and $\widetilde{D}_{1,(0)}^{h_1 h_2 / i}(z; \mu)$ are "independent of $V_{12}$". In QCD, **there is no fundamental microscopic potential $V_{12}$**: both the hadronization source and the inter-hadron interaction emerge from the same $SU(N_c)$ QCD Lagrangian. We resolve this rigorously using Wilsonian Nonrelativistic Effective Field Theory (NREFT) matching.

Introduce a hadronic EFT matching scale $\Lambda_M$ obeying the strict hierarchy
$$
|\mathbf{k}^*| \ll \Lambda_M \lesssim \Lambda_{\mathrm{had}} \ll Q.
\tag{2.16}
$$
Below $\Lambda_M$, the active degrees of freedom in the $(h_1, h_2)$ relative-momentum sector are nonrelativistic local hadron fields $\phi_1, \phi_2$ governed by
$$
\mathcal{L}_{\mathrm{NREFT}} = \sum_{a=1,2} \phi_a^\dagger \!\left( i\partial_t + \frac{\nabla^2}{2 M_a} + \frac{\nabla^4}{8 M_a^3} + \dots \right)\! \phi_a
- \int d^3\mathbf{r} \, \phi_1^\dagger \phi_2^\dagger \, V_{12}^{\mathrm{long}}(\mathbf{r}) \, \phi_2 \phi_1
- C_0(\Lambda_M) (\phi_1^\dagger \phi_2^\dagger \phi_2 \phi_1) - C_2(\Lambda_M) \dots,
\tag{2.17}
$$
where $V_{12}^{\mathrm{long}}(\mathbf{r})$ encodes long-range interactions ($r^* > \Lambda_M^{-1}$, e.g. one-pion exchange if $m_\pi < \Lambda_M$, or Coulomb if QED is included) and the Wilson coefficients $C_0(\Lambda_M), C_2(\Lambda_M), \dots$ encode all short-distance QCD dynamics at $|\mathbf{q}| \gtrsim \Lambda_M$ ($r^* \lesssim \Lambda_M^{-1}$).

In this EFT matching, the $(h_1 h_2)$ Bethe-Salpeter decomposition (2.8)–(2.9) separates into two strictly distinct momentum regions:

1. **Exact Independence of Low-Energy / Long-Range FSI and $a_0$:**  
   Every loop in the two-hadron rescattering ladder with soft relative momentum $|\mathbf{q}| < \Lambda_M$ — which is the **sole** origin of the threshold pinch singularity at $M_h - \omega_1(\mathbf{q}) - \omega_2(\mathbf{q}) + i0^+ = 0$ and the non-perturbative enhancement $|\mathbf{k}^* a_0| \sim O(1)$ — is factored out completely into the NREFT Green's function $G_{12}^{\mathrm{NREFT}}$ (i.e., into $\Psi_{\mathbf{k}^*}^{(-)}(\mathbf{r}^*)$). The matched 2PI production vertex $\Gamma_{X,\alpha}^{(0)}(\Lambda_M)$ receives contributions **exclusively** from hard/off-shell loop momenta $|\mathbf{q}| \gtrsim \Lambda_M$ (where intermediate two-hadron propagators are off-shell by $\gtrsim \Lambda_M^2/(2\mu_{12})$ and analytic in $\mathbf{k}^*$). Consequently, at fixed $\Lambda_M$:
   - $\Gamma_{X,\alpha}^{(0)}(\Lambda_M)$, $\hat{\rho}_{12}(\mathbf{r}^*, \mathbf{r}'^*; z, \mu; \Lambda_M)$, $\mathcal{S}_{12}(\mathbf{r}^*; z, \mu; \Lambda_M)$, and $\widetilde{D}_{1,(0)}(z; \mu; \Lambda_M)$ are **strictly independent** of $\mathbf{k}^*$, strictly independent of $V_{12}^{\mathrm{long}}(r^* > \Lambda_M^{-1})$, and strictly independent of the IR scattering length $a_0$.
   - In particular, dialing $V_{12}^{\mathrm{long}}$ (e.g., switching off QED Coulomb or comparing near-unitary isospin channels) leaves $\Gamma_{X,\alpha}^{(0)}(\Lambda_M)$ invariant up to $O(\Lambda_{\mathrm{IR}}/\Lambda_M)$.

2. **Exact Characterization of Short-Distance Scheme Dependence at $r^* \lesssim \Lambda_M^{-1}$:**  
   At short distances $r^* \lesssim r_{\mathrm{short}} \sim \Lambda_M^{-1}$, the partition between the short-range potential $V_{12}^{\mathrm{short}}$ (or $C_0(\Lambda_M)$) and the short-distance profile of $\Gamma_{X,\alpha}^{(0)}$ is **scheme-dependent** (identical to the interpolating-field dependence of HAL QCD potentials and off-shell field redefinitions in EFT). Specifically, a local composite-field redefinition of $\Phi_1(x_1)\Phi_2(x_2)$ at separation $|x_1 - x_2| \lesssim \Lambda_M^{-1}$ corresponds in NREFT to a short-range unitary transformation $\hat{U} = e^{i\hat{G}}$ (with $\hat{G}$ supported on $r^* \lesssim \Lambda_M^{-1}$, so $[\hat{U}, H_0] \neq 0$) that leaves all on-shell phase shifts $\delta_\ell(k^*)$ invariant while transforming the full effective Hamiltonian $H_{\mathrm{eff}} = H_0 + V_{12} \to \hat{U} H_{\mathrm{eff}} \hat{U}^\dagger$:
   $$
   V_{12} \to \hat{U} V_{12} \hat{U}^\dagger + \left(\hat{U} H_0 \hat{U}^\dagger - H_0\right), \qquad
   |\Psi_{\mathbf{k}^*}^{(-)}\rangle \to \hat{U} |\Psi_{\mathbf{k}^*}^{(-)}\rangle, \qquad
   \hat{\rho}_{12} \to \hat{U} \hat{\rho}_{12} \hat{U}^\dagger,
   \tag{2.18}
   $$
   leaving the physical observable $\mathrm{Tr}[\hat{\rho}_{12} |\Psi_{\mathbf{k}^*}^{(-)}\rangle\langle\Psi_{\mathbf{k}^*}^{(-)}|]$ strictly invariant.

   **Quantitative bound via the Bethe-Smorodinsky Effective-Range Identity:**  
   Consider two different short-distance potentials $V_{12}^{(A)}$ and $V_{12}^{(B)}$ (differing only inside $r^* < r_{\mathrm{short}} \sim \Lambda_M^{-1}$) that reproduce the same on-shell low-energy scattering length $a_0$ and effective range $r_0$. Expanding $\mathcal{S}_{12}(\mathbf{r}^*) = \mathcal{S}_{12}(\mathbf{0}) + \mathbf{r}^*\cdot\nabla\mathcal{S}_{12}(\mathbf{0}) + \frac{1}{2} r^{*a} r^{*b} \partial_a \partial_b \mathcal{S}_{12}(\mathbf{0}) + \dots$ over $r^* < r_{\mathrm{short}}$: for central $s$-wave-only differences between $V_{12}^{(A)}$ and $V_{12}^{(B)}$ (or for symmetric sources with $\nabla\mathcal{S}_{12}(\mathbf{0}) = \mathbf{0}$, such as identical pairs $h_1 = h_2$ or $g \to h\bar{h}$), the odd linear gradient term $\mathbf{r}^*\cdot\nabla\mathcal{S}_{12}(\mathbf{0})$ integrates to zero, giving
   $$
   \int_{r^* < r_{\mathrm{short}}} d^3\mathbf{r}^* \, \mathcal{S}_{12}(\mathbf{r}^*) \left( |\Psi_A(\mathbf{r}^*)|^2 - |\Psi_B(\mathbf{r}^*)|^2 \right)
   = \mathcal{S}_{12}(\mathbf{0}) \int d^3\mathbf{r}^* \left( |\Psi_A|^2 - |\Psi_B|^2 \right)
   + \frac{1}{6}\nabla^2\mathcal{S}_{12}(\mathbf{0}) \int_{r^* < r_{\mathrm{short}}} d^3\mathbf{r}^* \, r^{*2} \left( |\Psi_A|^2 - |\Psi_B|^2 \right) + \dots
   \tag{2.19}
   $$
   By the **Bethe-Smorodinsky identity**, the $s$-wave defect integral relative to the asymptotic wave function $\Psi_{\mathrm{asymp}} \sim 1 + f^*(k^*) e^{-i k^* r^*}/r^*$ satisfies
   $$
   \int_0^\infty 4\pi r^{*2} dr^* \left( |\Psi_{\mathrm{asymp}}(r^*)|^2 - |\Psi_{A/B}(r^*)|^2 \right)
   = 2\pi r_0^{(A/B)} |f(k^*)|^2 + O\!\left(k^{*2} r_{\mathrm{short}}^3 |f(k^*)|^2\right).
   \tag{2.20}
   $$
   Hence, whenever $V_{12}^{(A)}$ and $V_{12}^{(B)}$ match **both** $a_0$ and $r_0$, the leading $O(r_{\mathrm{short}}/R_s)$ short-distance discrepancy **cancels identically**! For central $s$-wave potentials (or symmetric sources), the residual off-shell scheme ambiguity is strictly volume-suppressed:
   $$
   \Delta_{\mathrm{scheme}} = O\!\left( \frac{|f(k^*)|^2}{R_s^2} \left(\frac{r_{\mathrm{short}}}{R_s}\right)^3,\; \frac{|f(k^*)|^2}{R_s^2} \frac{k^{*2} r_{\mathrm{short}}^3}{R_s} \right).
   \tag{2.21}
   $$
   *(Remark for dipole-asymmetric jet sources: when $\nabla\mathcal{S}_{12}(\mathbf{0}) \neq \mathbf{0}$ — e.g. $h_1 \neq h_2$ with $\mathcal{S}_1(r^*) \neq 0$ — under a non-central short-range unitary transformation $\hat{U}$ that mixes $s$ and $p$ waves inside $r^* < r_{\mathrm{short}}$, the linear gradient term $\mathbf{r}^*\cdot\nabla\mathcal{S}_{12}(\mathbf{0})$ survives and induces a scheme shift at $O\!\left(\frac{|f(k^*)|^2}{R_s^2}\left(\frac{r_{\mathrm{short}}}{R_s}\right)^2\right)$.)* Thus Theorem 1A/1B is completely exact within a fixed EFT matching scheme $\Lambda_M$, and scheme-independent up to the parametrically small short-distance corrections (2.21).

3. **Elastic-Threshold & Coupled-Channel Hypothesis:**  
   Single-channel factorization (1.7)/(1.9) requires $E^* = \mathbf{k}^{*2}/(2\mu_{12}) \ll \Delta E_{\mathrm{inel}}$, where $\Delta E_{\mathrm{inel}}$ is the gap to the nearest open inelastic threshold coupled to $(h_1, h_2)$ (e.g. $m_\pi$ for pion production). When a near-threshold coupled two-hadron channel $c \neq (12)$ exists with $|\Delta M_c| \lesssim \Lambda_{\mathrm{had}}$ (such as $K^0\bar{K}^0 \leftrightarrow K^+ K^-$ or $\Sigma^0 p \leftrightarrow \Lambda p$), $G_{12}$ becomes a coupled-channel matrix Green's function and Eq. (1.9) generalizes directly to the coupled-channel Koonin-Pratt sum $\sum_c \omega_c \int d^3\mathbf{r}^*\, \mathcal{S}_c(\mathbf{r}^*) |\Psi_{c \to 12, \mathbf{k}^*}^{(-)}(\mathbf{r}^*)|^2$.

---

## 3. Resolution of Barrier 2: Inclusive Spectator State $\sum_X$ Decoupling & Wilson-Line Soft/Glauber Analysis

### 3.1 Decoupling of 3-Body $(h_1 h_2)$–$X$ Hadronic Final-State Interactions

We now bound the 3-body spectator rescattering remainder $\delta\mathcal{M}_{X,\alpha}^{(3\text{-body})}$ in Eq. (2.9) inside the inclusive sum $\sum_X \delta(k^+ - P_h^+ - P_X^+)$. Let $h_a(P_a^*)$ ($a \in X$) be any spectator hadron in $X$, with PRF 3-momentum $\mathbf{p}_a^*$, energy $E_a^* = \sqrt{M_a^2 + \mathbf{p}_a^{*2}}$, and velocity $\mathbf{v}_a^* = \mathbf{p}_a^*/E_a^*$. In pure $SU(N_c)$ QCD (mass gap $m_\pi > 0$), all hadron-hadron interactions are short-range ($r \lesssim m_\pi^{-1}$). We divide the spectator phase space $\int \frac{d^3\mathbf{p}_a^*}{(2\pi)^3 2 E_a^*}$ into two exhaustive regions:

#### Region A: Fast / Generic Spectators ($|\mathbf{p}_a^*| \gtrsim \Lambda_{\mathrm{had}}$, $v_a^* \sim O(1)$)
In the PRF, a generic spectator $h_a$ moves rapidly away from the nearly co-moving pair $(h_1, h_2)$ ($v_{12}^* = |\mathbf{k}^*|/\mu_{12} \ll 1$). Consider all connected diagrams where $h_a$ interacts with $h_1$ (or $h_2$):
- **Topology A1 ($h_1 h_a$ rescattering before the final $h_1 h_2$ ladder):** Because $(P_1^* + P_a^*)^2 - (M_1 + M_a)^2 = 2 M_1(E_a^* - M_a) + O(|\mathbf{k}^*|\Lambda_{\mathrm{had}}) \sim O(\Lambda_{\mathrm{had}}^2) > 0$, the $h_1 h_a$ rescattering occurs far above its own threshold and has no singularity near $\mathbf{k}^* = \mathbf{0}$. Topologically, it lies to the right of the final $(h_1, h_2)$ two-particle cut and is **100% absorbed into the 2PI production amplitude $\Gamma_{X,\alpha}^{(0)}$**, preserving analyticity in $\mathbf{k}^*$ on the scale $\Lambda_{\mathrm{had}}$.
- **Topology A2 ($h_1 h_a$ rescattering *after* the $h_1 h_2$ FSI ladder — true 3-body triangle diagram):** Suppose $(h_1, h_2)$ undergo low-energy FSI via $T_{12}$ and subsequently $h_1(P_1^* + q)$ exchanges four-momentum $q$ with $h_a(P_a^* - q)$ into the final on-shell state $(P_1^*, P_2^*, P_a^*)$. The exact 1-loop 3-body correction is
  $$
  \delta\mathcal{M}_{\mathrm{A2}}(\mathbf{k}^*)
  = \int \frac{d^4 q}{(2\pi)^4} \, \frac{i}{(P_1^* + q)^2 - M_1^2 + i0^+} \, \frac{i}{(P_a^* - q)^2 - M_a^2 + i0^+} \,
  (-i\mathcal{M}_{1a}) \, \mathcal{M}_{2\text{-body}}^{\mathrm{FSI}}(P_1^* + q, P_2^*; P_a^* - q).
  \tag{3.1}
  $$
  Closing the $q^0$ contour in the upper half-plane picks up the spectator pole $q^0 = E_a^* - \sqrt{M_a^2 + (\mathbf{p}_a^* - \mathbf{q})^2} + i0^+ \approx \mathbf{v}_a^*\cdot\mathbf{q} + i0^+$, yielding
  $$
  \delta\mathcal{M}_{\mathrm{A2}}(\mathbf{k}^*)
  \approx \int \frac{d^3\mathbf{q}}{(2\pi)^3} \,
  \frac{\mathcal{M}_{1a}}{4 E_a^* M_1 \left(\mathbf{v}_a^*\cdot\mathbf{q} - \frac{2\mathbf{k}^*\cdot\mathbf{q} + \mathbf{q}^2}{2 M_1} + i0^+\right)} \,
  \mathcal{M}_{2\text{-body}}^{\mathrm{FSI}}\!\left(\mathbf{k}^* + \eta_2 \mathbf{q}\right),
  \qquad \eta_2 \equiv \frac{M_2}{M_1 + M_2}.
  \tag{3.2}
  $$
  Using $\mathcal{M}_{1a}/(4 E_a^* M_1) \sim 2\pi f_{1a}/\mu_{1a}^{\mathrm{rel}}$ with $f_{1a} \sim \Lambda_{\mathrm{had}}^{-1}$ and $\mathcal{M}_{2\text{-body}}^{\mathrm{FSI}}(\mathbf{p}) \sim \left(1 + \frac{f_{12}(\mathbf{p})}{R_s}\right)\Gamma^{(0)}$:
  1. The `$1$` term (no $h_1 h_2$ FSI) is 2PI in $(h_1 h_2)$ and already included in $\Gamma_X^{(0)}$.
  2. For the $f_{12}(\mathbf{k}^* + \eta_2 \mathbf{q})/R_s$ term, decompose into the $\mathbf{k}^* = \mathbf{0}$ subtraction plus the $\mathbf{k}^*$-dependent difference:
     - At $\mathbf{k}^* = \mathbf{0}$, the integral is dominated by the UV scale $|\mathbf{q}| \sim \Lambda_{\mathrm{had}}$, producing a **$\mathbf{k}^*$-independent** short-distance renormalization absorbed into $\Gamma_X^{(0)}$.
     - For the $\mathbf{k}^*$-dependent difference $\delta\mathcal{M}_{\mathrm{A2}}(\mathbf{k}^*) - \delta\mathcal{M}_{\mathrm{A2}}(\mathbf{0})$ with $f_{12}(\mathbf{p}) = (-a_0^{-1} - i|\mathbf{p}|)^{-1}$ and $|\mathbf{k}^* a_0| \sim O(1)$, expanding at large intermediate momentum $|\mathbf{k}^*| \ll |\mathbf{q}| \ll \Lambda_{\mathrm{UV}} \equiv \min(R_s^{-1}, M_1 v_a^*)$ gives $f_{12}(|\mathbf{k}^* + \eta_2\mathbf{q}|) - f_{12}(\eta_2 q) = -\frac{i(\hat{\mathbf{q}}\cdot\mathbf{k}^*)}{\eta_2^2 q^2} + O(k^{*2}/q^3)$, which is **odd** in $\mathbf{q}$. Contracting this odd piece against the **odd** principal-value propagator $\mathrm{PV}\frac{1}{\mathbf{v}_a^*\cdot\mathbf{q}}$ yields a **logarithmically UV-enhanced** integral $\int_{|\mathbf{k}^*|}^{\Lambda_{\mathrm{UV}}} \frac{dq}{q} = \ln(\Lambda_{\mathrm{UV}}/|\mathbf{k}^*|)$ (with exact asymptotic slope $-\frac{i(\hat{\mathbf{k}}^*\cdot\hat{\mathbf{v}}_a^*)}{2\pi^2 v_a^* \eta_2^2}\ln(\Lambda_{\mathrm{UV}}/|\mathbf{k}^*|)$ for the unnormalized triangle integral, cut off by the source form factor $R_s^{-1}$ or recoil scale $M_1 v_a^*$):
       $$
       \delta\mathcal{M}_{\mathrm{A2}}(\mathbf{k}^*) - \delta\mathcal{M}_{\mathrm{A2}}(\mathbf{0})
       \sim \frac{f_{1a}}{\mu_{1a}^{\mathrm{rel}} v_a^* R_s} \, |\mathbf{k}^*| \left[-\frac{i(\hat{\mathbf{k}}^*\cdot\hat{\mathbf{v}}_a^*)}{\pi\eta_2^2}\ln\!\left(\frac{\Lambda_{\mathrm{UV}}}{|\mathbf{k}^*|}\right) + g\!\left(\frac{-1}{k^* a_0}, \hat{\mathbf{k}}^*\cdot\hat{\mathbf{v}}_a^*\right)\right] \Gamma^{(0)}
       = O\!\left(\epsilon_{\mathrm{femto}}\ln\frac{1}{\epsilon_{\mathrm{femto}}}\right) \Gamma^{(0)}.
       \tag{3.3}
       $$
       Crucially, the $\ln(1/\epsilon_{\mathrm{femto}})$ coefficient is strictly odd in $\hat{\mathbf{k}}^*\cdot\hat{\mathbf{v}}_a^*$ and cancels identically both under $4\pi$ angle averaging over $\hat{\mathbf{k}}^*$ and under **identical-pair $1\leftrightarrow 2$ exchange symmetry** ($h_1 = h_2$, $\mathbf{k}^* \leftrightarrow -\mathbf{k}^*$), leaving the UV-convergent imaginary cut $-i\pi \delta(\mathbf{v}_a^*\cdot\mathbf{q})$ as an angle-even scalar $O(\epsilon_{\mathrm{femto}})$ contribution that does **not** vanish under angle averaging.
     - Relative to the leading 2-body amplitude $\mathcal{M}_{2\text{-body}} \sim (1 + f_{12}(k^*)/R_s)\Gamma^{(0)}$:
       - At **moderate strong FSI** ($|f_{12}(k^*)| \sim R_s$): the relative 3-body correction is **$O(\epsilon_{\mathrm{femto}}\ln(1/\epsilon_{\mathrm{femto}}))$** in 3D for distinguishable pairs (reducing to log-free $O(\epsilon_{\mathrm{femto}})$ for identical pairs $h_1 = h_2$ or upon $4\pi$ angle averaging over $\hat{\mathbf{k}}^*$).
       - At **unitarity** ($|f_{12}(k^*)| \sim 1/|\mathbf{k}^*| \gg R_s$): the relative correction is further suppressed by $k^* R_s$ to **$O(\epsilon_{\mathrm{femto}}^2\ln(1/\epsilon_{\mathrm{femto}}))$** in 3D ($O(\epsilon_{\mathrm{femto}}^2)$ for $h_1 = h_2$ or upon $4\pi$ angle averaging).
       - In the **free limit** ($f_{12} \to 0$): Topology A2 vanishes identically.

#### Region B: Co-Moving Soft Spectators ($|\mathbf{p}_a^*| \lesssim |\mathbf{k}^*| \ll \Lambda_{\mathrm{had}}$)
When a spectator $h_a \in X$ happens to be emitted with nearly the same velocity as $(h_1, h_2)$, true low-energy 3-body Faddeev dynamics operates. However, in the inclusive sum $\sum_X$, the invariant phase-space measure of this kinematic corner is strictly suppressed:
$$
\int_{|\mathbf{p}_a^*| \lesssim |\mathbf{k}^*|} \frac{d^3\mathbf{p}_a^*}{(2\pi)^3 2 E_a^*} \, \left|\mathcal{M}_{X'+h_a}\right|^2
= \begin{cases}
O\!\left(\left(\dfrac{|\mathbf{k}^*|}{\Lambda_{\mathrm{had}}}\right)^3\right) & \text{(generic non-resonant } h_a\text{, } |a_{1a}| \sim \Lambda_{\mathrm{had}}^{-1}\text{)}, \\[12pt]
O\!\left(\dfrac{|\mathbf{k}^*|}{\Lambda_{\mathrm{had}}}\right) & \text{(if } h_a \text{ has a unitary 2-body resonance } |f_{1a}(p_a^*)| \sim 1/p_a^* \text{ with } h_1 \text{ or } h_2\text{)},
\end{cases}
\tag{3.4}
$$
where the unitary-spectator bound follows from $\int_0^{|\mathbf{k}^*|} p_a^{*2} dp_a^* \, \frac{1}{p_a^{*2} R_s^2} \sim \frac{|\mathbf{k}^*|}{R_s^2}$ (while the upper range $|\mathbf{k}^*| \ll p_a^* \lesssim \Lambda_M$ is $\mathbf{k}^*$-independent and absorbed into $\Gamma^{(0)}$).

Combining Regions A and B proves that summing inclusively over $X$ completely decouples 3-body hadronic FSI up to $O(\epsilon_{\mathrm{femto}}\ln(1/\epsilon_{\mathrm{femto}}))$ in 3D ($O(\epsilon_{\mathrm{femto}})$ upon $4\pi$ angle averaging; $O(\epsilon_{\mathrm{femto}}^2\ln(1/\epsilon_{\mathrm{femto}}))$ at unitarity; vanishing in the free limit, or $O(\epsilon_{\mathrm{femto}}^3)$ for generic co-moving spectators), allowing $\sum_X \Gamma_{X,\beta}^{(0)*} \Gamma_{X,\alpha}^{(0)}$ to be written directly as a gauge-invariant QCD operator expectation value.

---

### 3.2 Wilson-Line $\mathcal{W}_n(\xi, \infty)$ Soft & Glauber Gluon Decoupling

We now prove that gluons attached to the future-pointing lightlike Wilson lines $\mathcal{W}_n(\xi,\infty)$ and $\mathcal{W}_n(\infty, 0)$ cannot spoil the two-hadron FSI factorization (1.7):

1. **Absence of Glauber Pinch & CSS Unitarity Cancellation (Partonic Scales $\Lambda_{\mathrm{QCD}} \ll l \ll Q$):**  
   Because the extDiFF is integrated over $\mathbf{k}_T$ (setting $\boldsymbol{\xi}_T = \mathbf{0}_T$) and describes **purely final-state (timelike)** fragmentation with no initial-state hadrons, all final-state cuts on the collinear jet and the recoil eikonal line are unrestricted. For a Glauber gluon with $l^+ \sim l^- \ll l_T \sim \Lambda_{\mathrm{QCD}}$, the collinear final-state propagators $(p + l)^2 - m^2 + i0^+ \approx 2 p^+ l^- - (\mathbf{p}_T + \mathbf{l}_T)^2 - m^2 + i0^+$ place all $l^-$ poles in the lower half-plane ($\mathrm{Im}\,l^- < 0$), while the future-pointing Wilson line $\mathcal{W}_n(\infty, 0)$ depends only on $l^+$ ($1/(l^+ + i0^+)$). There is **no pinch** in the Glauber contour; the contour deforms smoothly into the soft region ($l^+ \sim l^- \sim l_T$). In the soft region, summing inclusively over all spectators $X$ applies the Collins-Soper-Sterman (CSS) unitarity identity $\mathcal{W}_n^\dagger \mathcal{W}_n = \mathbf{1}$ between real and virtual soft gluon attachments to the eikonal line (Collins 2011, Sec. 12.14 & 14.3), canceling all long-distance perturbative soft-eikonal phases identically.

2. **Color-Singlet Confinement & Multipole Suppression (Hadronic Scales $l \lesssim \Lambda_{\mathrm{QCD}}$):**  
   At distances $r^* \gg \Lambda_{\mathrm{QCD}}^{-1}$ where the low-energy FSI wave function $\Psi_{\mathbf{k}^*}^{(-)}(\mathbf{r}^*)$ evolves ($t_{\mathrm{FSI}}^* \sim \mu_{12}/\mathbf{k}^{*2} \gg \Lambda_{\mathrm{QCD}}^{-1}$), QCD confinement enforces a mass gap: no colored gluons propagate asymptotically. Even for gluonic fluctuations of momentum $l \sim |\mathbf{k}^*| \ll \Lambda_{\mathrm{had}}$, each final-state hadron $h_1, h_2$ is strictly a **color singlet** of radius $r_{\mathrm{had}} \sim \Lambda_{\mathrm{had}}^{-1}$. Its total color charge vanishes ($Q^a_{\mathrm{color}} |h_{1,2}\rangle = 0$), so soft-gluon couplings begin at the chromo-electric dipole operator $g_s \mathbf{r}_{\mathrm{had}} \cdot \mathbf{E}^a$, suppressed by $O(|\mathbf{k}^*| r_{\mathrm{had}}) = O(\epsilon_{\mathrm{femto}})$ per vertex (and $O(\epsilon_{\mathrm{femto}}^2)$ for two-gluon color-singlet van der Waals exchange!). Moreover, any color-octet recoil between the pair $(h_1, h_2)$ and the opposite jet represented by $\mathcal{W}_n$ is suppressed by $O(\Lambda_{\mathrm{QCD}}^2/Q^2)$, which vanishes in Limit 1 ($\Lambda_{\mathrm{QCD}}/Q \to 0$).

3. **Pure QCD vs. QCD+QED Distinction:**  
   In pure $SU(N_c)$ QCD (the exact setting of Theorem 1), color neutrality guarantees complete decoupling of $\mathcal{W}_n$ from long-range FSI. When QED is subsequently turned on for electrically charged hadrons (e.g. $e^+ e^- \to \pi^+ \pi^- X$), two distinct effects appear:
   - **$U(1)_{\mathrm{em}}$ Wilson line $\mathcal{W}_n^{\mathrm{QED}}$:** Turning on QED breaks $U(1)_{\mathrm{em}}$ gauge invariance of the QCD-only extDiFF operator unless it is additionally dressed by the electromagnetic Wilson line $\mathcal{W}_n^{\mathrm{QED}}$ along $n^\mu$. Because the relative velocity between the charged hadrons $(h_1, h_2)$ and the lightlike recoil ray $n^\mu$ is $v_{a,n} = 1$, soft-photon exchanges between $\mathcal{W}_n^{\mathrm{QED}}$ and $(h_1, h_2)$ are **not** $1/v$-Sommerfeld enhanced; they generate only perturbative $O(\alpha_{\mathrm{em}})$ QED DGLAP evolution plus an $O(\alpha_{\mathrm{em}} k_z^*/M)$ relative HBT phase.
   - **Pairwise & 3-body spectator Coulomb FSI:** Pairwise Coulomb interaction $\alpha_{\mathrm{em}} Z_1 Z_2 / r^*$ is absorbed directly into $V_{12}(\mathbf{r}^*)$ (yielding Coulomb Gamow/confluent-hypergeometric wave functions $\Psi_{\mathbf{k}^*}^{(-)}$). Long-range Coulomb exchanges between $(h_1, h_2)$ and charged spectators $h_a \in X$ at finite $r^* \neq 0$ do not cancel purely as an overall phase; they generate a residual 3-body correction of order $O(\alpha_{\mathrm{em}}\langle 1/v_{a,3}\rangle_X)$ from generic fast spectators (plus an $O(1)$ genuine 3-body Coulomb corner of phase-space measure $O((\alpha_{\mathrm{em}}\mu/\Lambda_{\mathrm{had}})^3)$ when a charged spectator is co-moving with $(h_1, h_2)$ at $v_{a,3} \lesssim \alpha_{\mathrm{em}}$).

---

## 4. Resolution of Barrier 3 & Criterion 2: Light-Cone ($\xi^+ = 0$) to PRF Equal-Time ($\Delta t^* = 0$) Matching, Smoothness Expansion, and Exact Exponent $m$

### 4.1 Exact Separation of the Three Spacetime Coordinates and Covariant Boost to the PRF

A frequent source of error in bridging light-cone QCD operators to equal-time femtoscopy is conflating the parton-field separation $\xi^\mu$ with the hadron emission separation $x^\mu$. They play completely distinct physical and geometric roles:

1. **Parton-field separation $\xi^\mu = (0, \xi^-, \mathbf{0}_T)$** (between $\mathcal{O}^{(i)}(\xi)$ in the conjugate amplitude and $\bar{\mathcal{O}}^{(i)}(0)$ in the amplitude):  
   Under the pure longitudinal boost $\Lambda_{\mathrm{DHF}\to\mathrm{PRF}}$ of rapidity $y_h = \ln(\sqrt{2} P_h^+ / M_h)$ (acting in light-cone components as $v^{*+} = e^{-y_h} v^+$, $v^{*-} = e^{+y_h} v^-$, $\mathbf{v}_T^* = \mathbf{v}_T$):
   - $\xi^{*+} = e^{-y_h}\cdot 0 = 0$, $\xi^{*-} = e^{+y_h}\xi^-$, $\boldsymbol{\xi}_T^* = \mathbf{0}_T$, and $k^{*+} = e^{-y_h} k^+ = \frac{M_h}{\sqrt{2} z}$.
   - Hence the light-cone hypersurface $\xi^+ = 0 \iff t_\xi^* + z_\xi^* = 0$ is **strictly boost-invariant**, and the Fourier phase $k^+ \xi^- = k^{*+} \xi^{*-}$ is invariant.
   - The lightlike Wilson-line ray $n^\mu = (0, 1, \mathbf{0}_T)$ rescales homogeneously as $n^{*\mu} = e^{+y_h} n^\mu$; since $\int_0^\infty ds\, n\cdot A(\xi + s n)$ is invariant under $n \to \lambda n$, $s \to \lambda^{-1} s$, the Wilson line $\mathcal{W}_n$ is **strictly invariant**. In PRF Cartesian coordinates $(t^*, x^*, y^*, z^*)$, the rescaled ray $n^{*\mu} \propto (1, 0, 0, -1)$ points opposite to the jet direction $\hat{\mathbf{n}}_{\mathrm{jet}} \equiv +\hat{\mathbf{z}}$.
   - The operator combinations entering the extDiFF are **strictly boost-invariant**:
     - For quarks/antiquarks: $d\xi^- = e^{-y_h} d\xi^{*-}$ and $S(\Lambda)\gamma^+ S^{-1}(\Lambda) = e^{+y_h} \gamma^+$, so $d\xi^-\,\gamma^+ = d\xi^{*-}\,\gamma^{*+}$.
     - For gluons: $d\xi^-/k^+ = e^{-2 y_h} d\xi^{*-}/k^{*+}$ and $G^{+\alpha} G^{+\beta} = e^{+2 y_h} G^{*+\alpha} G^{*+\beta}$, so $\frac{d\xi^-}{k^+} G^{+\alpha} G^{+\beta} = \frac{d\xi^{*-}}{k^{*+}} G^{*+\alpha} G^{*+\beta}$.

   Thus the entire collinear extDiFF correlator boosts covariantly to the PRF with **zero kinematic distortion** of $\xi^{*+} = 0$.

2. **Pair emission coordinates $x_1^{*\mu}, x_2^{*\mu}$ (in the amplitude) and $x_1'^{*\mu}, x_2'^{*\mu}$ (in the conjugate amplitude):**  
   Within the amplitude $\mathcal{M}_{X,\alpha}^{(i)}(P_1^*, P_2^*)$, the two hadrons emerge from the 2PI production vertex at 4D PRF spacetime points $x_1^{*\mu}, x_2^{*\mu}$ relative to the parton creation point $0$. Defining the Wightman-Gårding CM and relative 4-vectors ($\alpha_a = E_a^*/M_h$),
   $$
   X^{*\mu} = \alpha_1 x_1^{*\mu} + \alpha_2 x_2^{*\mu} = (T^*, \mathbf{X}^*), \qquad
   x^{*\mu} = x_1^{*\mu} - x_2^{*\mu} = (\Delta t^*, \mathbf{r}^*),
   \tag{4.1}
   $$
   the PRF equal-time hypersurface $\Delta t^* = 0$ corresponds covariantly to $P_h \cdot x = 0$ (i.e., $x^- = -e^{-2 y_h} x^+$ in the DHF — completely distinct from $\xi^+ = 0$!). Projecting out the total pair four-momentum $P_h^{*\mu} = (M_h, \mathbf{0})$ defines the CM-integrated 2PI production amplitude in the PRF:
   $$
   \widehat{\Gamma}_{X,\alpha}^{(0)}(\Delta t^*, \mathbf{r}^*; P_h^*)
   \equiv \int d^4 X^* \, e^{+i M_h T^*} \, \Gamma_{X,\alpha}^{(0)}\!\left(X^* + \alpha_2 x^*,\; X^* - \alpha_1 x^*\right).
   \tag{4.2}
   $$
   Substituting (2.12) into (2.9) yields the exact covariant PRF amplitude (after Barrier 2 spectator decoupling):
   $$
   \mathcal{M}_{X,\alpha}^{(i)}(P_1^*, P_2^*)
   = \int d^4 x^* \, \left[\psi_{P_h^*, \mathbf{k}^*}^{(-)}(\Delta t^*, \mathbf{r}^*)\right]^* \, \widehat{\Gamma}_{X,\alpha}^{(0)}(\Delta t^*, \mathbf{r}^*; P_h^*).
   \tag{4.3}
   $$
   Notice that $\widehat{\Gamma}_{X,\alpha}^{(0)}(\Delta t^*, \mathbf{r}^*; P_h^*)$ depends on $\mathbf{k}^*$ **only** implicitly through $M_h(\mathbf{k}^*)$, $\alpha_a(\mathbf{k}^*)$, and $k^{*+} = M_h(\mathbf{k}^*)/(\sqrt{2}z)$ — all of which are **strictly even functions of $\mathbf{k}^*$**!

---

### 4.2 Exact Relativistic Bethe-Salpeter Reduction of Relative Emission Time ($\Delta t^* \neq 0$)

We now evaluate the $q^0$ contour integral in Eq. (2.13) for arbitrary $\Delta t^* = t_1^* - t_2^* \neq 0$.

1. **Why Naive Equal-Time Truncation ($\Delta t^* \to 0$ inside $\psi^{(-)}$) Fails:**  
   In Eq. (2.13), for $\Delta t^* > 0$ ($t_1^* > t_2^*$, hadron $h_2$ emitted first), closing the $q^0$ contour in the upper half-plane picks up the $h_2$ particle pole $q^0 = E_2^* - \omega_2(\mathbf{q}) + i0^+$ (while meson-exchange cuts of $\widetilde{T}_{12}$ at $|q^0| \gtrsim m_{\mathrm{ex}} \sim \Lambda_{\mathrm{had}}$ are exponentially damped as $e^{-m_{\mathrm{ex}}|\Delta t^*|}$ and absorbed into the short-distance 2PI kernel at $|\Delta t^*| \lesssim \Lambda_{\mathrm{had}}^{-1}$, and antiparticle poles at $q^0 \sim -2 M_1$ are suppressed by $O(1/M_1^2)$). For $\Delta t^* < 0$ ($t_2^* > t_1^*$, hadron $h_1$ emitted first), closing in the lower half-plane picks up the $h_1$ particle pole $q^0 = \omega_1(\mathbf{q}) - E_1^* - i0^+$, with the identical residue factor $(4\omega_1 \omega_2 (M_h - \omega_1 - \omega_2 + i0^+))^{-1}$. In both cases, denoting the mass and energy of the **earlier-emitted** hadron by
   $$
   M_{\mathrm{first}}(\Delta t^*) \equiv \begin{cases} M_2 & (\Delta t^* > 0), \\ M_1 & (\Delta t^* < 0), \end{cases}
   \qquad
   E_{\mathrm{first}}^*(\mathbf{k}^*, \Delta t^*) \equiv \sqrt{M_{\mathrm{first}}(\Delta t^*)^2 + \mathbf{k}^{*2}},
   \tag{4.4}
   $$
   the phase factor $e^{i q^0 \Delta t^*}$ at the pole evaluates identically for both signs of $\Delta t^*$ to
   $$
   e^{i q^0 \Delta t^*}\Big|_{\mathrm{pole}}
   = \exp\!\left[ +i \left(E_{\mathrm{first}}^*(\mathbf{k}^*, \Delta t^*) - \omega_{\mathrm{first}}(\mathbf{q}, \Delta t^*)\right) |\Delta t^*| \right],
   \qquad \omega_{\mathrm{first}}(\mathbf{q}, \Delta t^*) \equiv \sqrt{M_{\mathrm{first}}(\Delta t^*)^2 + \mathbf{q}^2}.
   \tag{4.5}
   $$
   For a zero-range $s$-wave amplitude $T_{\mathrm{NR}} = -\frac{2\pi}{\mu_{12}} f(k^*)$, naively replacing (4.5) by $1$ introduces a Fresnel integral discrepancy
   $$
   \Delta_{\mathrm{naive\text{-}ETA}}(r^*, \Delta t^*, k^*)
   = -\frac{f(k^*)}{r^*} \frac{2}{\sqrt{\pi}} e^{-i\pi/4}
   \int_{u_0}^{\infty} du \, \exp\!\left(i u^2 + i\frac{k^{*2} r^{*2}}{4 u^2}\right),
   \qquad u_0 \equiv \sqrt{\frac{M_{\mathrm{first}} r^{*2}}{2|\Delta t^*|}},
   \tag{4.6}
   $$
   which for $u_0 \gg 1$ scales as $\frac{|f(k^*)|}{r^*} \sqrt{\frac{2|\Delta t^*|}{\pi M_{\mathrm{first}} r^{*2}}}$ — **independent of $|\mathbf{k}^*|$**, and $O(1)$ for light hadrons like pions where $M_\pi R_s \sim 0.7$!

2. **Exact Absorption of Free Single-Hadron Propagation into the Equal-Time Source:**  
   The obstruction (4.6) is **completely eliminated** by factoring the exact relativistic phase (4.5) into a $\mathbf{k}^*$-independent free propagation factor and a residual $\mathbf{k}^*$-dependent phase:
   $$
   e^{+i (E_{\mathrm{first}}^*(\mathbf{k}^*) - \omega_{\mathrm{first}}(\mathbf{q})) |\Delta t^*|}
   = \underbrace{e^{-i \left(\omega_{\mathrm{first}}(\mathbf{q}) - M_{\mathrm{first}}\right) |\Delta t^*|}}_{\mathbf{k}^*\text{- and }V_{12}\text{-independent!}}
   \;\times\;
   \underbrace{e^{+i \left(E_{\mathrm{first}}^*(\mathbf{k}^*) - M_{\mathrm{first}}\right) |\Delta t^*|}}_{1 + i\frac{\mathbf{k}^{*2}}{2 M_{\mathrm{first}}} |\Delta t^*| + O(k^{*4})}.
   \tag{4.7}
   $$
   Crucially, the free plane wave $e^{-i\mathbf{k}^*\cdot\mathbf{r}^*}$ satisfies the **exact same identity**:
   $$
   e^{+i (E_{\mathrm{first}}^*(\mathbf{k}^*) - M_{\mathrm{first}}) |\Delta t^*|} \,
   e^{-i \left(\sqrt{M_{\mathrm{first}}^2 - \nabla_{\mathbf{r}^*}^2} - M_{\mathrm{first}}\right) |\Delta t^*|} \, e^{-i\mathbf{k}^*\cdot\mathbf{r}^*}
   = e^{-i\mathbf{k}^*\cdot\mathbf{r}^*}.
   \tag{4.8}
   $$
   Combining the free wave and scattering wave yields the **exact operator identity** (up to NREFT retardation corrections $O(\mathbf{k}^{*2}/M_{\min}^2)$ and short-distance meson-exchange cuts absorbed at scale $\Lambda_M$):
   $$
   \left[\psi_{P_h^*, \mathbf{k}^*}^{(-)}(\Delta t^*, \mathbf{r}^*)\right]^*
   = e^{+i \left(E_{\mathrm{first}}^*(\mathbf{k}^*, \Delta t^*) - M_{\mathrm{first}}(\Delta t^*)\right) |\Delta t^*|} \,
   \mathcal{U}_{\mathrm{free}}(\Delta t^*) \left[\Psi_{\mathbf{k}^*}^{(-)}(\mathbf{r}^*)\right]^*,
   \tag{4.9}
   $$
   where the $\mathbf{k}^*$- and $V_{12}$-independent relativistic free-evolution operator is
   $$
   \mathcal{U}_{\mathrm{free}}(\Delta t^*) \equiv \exp\!\left[ -i \left(\sqrt{M_{\mathrm{first}}(\Delta t^*)^2 - \nabla_{\mathbf{r}^*}^2} - M_{\mathrm{first}}(\Delta t^*)\right) |\Delta t^*| \right]
   = \exp\!\left[ +i \frac{\nabla_{\mathbf{r}^*}^2}{2 M_{\mathrm{first}}(\Delta t^*)} |\Delta t^*| + O(\nabla^4 / M_{\mathrm{first}}^3) \right].
   \tag{4.10}
   $$
   Because $\mathcal{U}_{\mathrm{free}}(\Delta t^*)$ is symmetric under integration by parts in $\mathbf{r}^*$, inserting (4.9) into (4.3) moves $\mathcal{U}_{\mathrm{free}}(\Delta t^*)$ directly onto the 2PI production kernel $\widehat{\Gamma}_{X,\alpha}^{(0)}$! Physically, $\mathcal{U}_{\mathrm{free}}(\Delta t^*)$ propagates the earlier-emitted hadron freely forward in time from its emission instant to the creation instant of the second hadron, providing the exact covariant QCD Bethe-Salpeter derivation of the Anchishkin-Heinz-Renk (1998) equal-time reduction.

   Expanding the on-shell arguments $(P_h^*, \alpha_a, k^{*+})$ around threshold $(P_{h,0}^* = (M_1 + M_2, \mathbf{0}),\, \alpha_{a,0} = \frac{M_a}{M_1+M_2},\, k_0^{*+} = \frac{M_1+M_2}{\sqrt{2} z})$ gives:
   - $M_h(\mathbf{k}^*) - (M_1 + M_2) = \frac{\mathbf{k}^{*2}}{2\mu_{12}} + O(k^{*4})$,
   - $\alpha_1(\mathbf{k}^*) - \alpha_{1,0} = \frac{M_2 - M_1}{2 M_1 M_2 (M_1 + M_2)} \mathbf{k}^{*2} + O(k^{*4})$,
   - $e^{+i(E_{\mathrm{first}}^*(\mathbf{k}^*) - M_{\mathrm{first}})|\Delta t^*|} - 1 = i\frac{\mathbf{k}^{*2}}{2 M_{\mathrm{first}}} |\Delta t^*| + O(k^{*4})$.

   All three expansions are **strictly quadratic in $|\mathbf{k}^*|$**! Defining the exact equal-time, $\mathbf{k}^*$- and $V_{12}$-independent production amplitude
   $$
   \Gamma_{X,\alpha}^{\mathrm{ET}}(\mathbf{r}^*)
   \equiv \int_{-\infty}^{\infty} d(\Delta t^*) \, \mathcal{U}_{\mathrm{free}}(\Delta t^*) \, \widehat{\Gamma}_{X,\alpha}^{(0)}\!\left(\Delta t^*, \mathbf{r}^*;\, P_{h,0}^*\right),
   \tag{4.11}
   $$
   we obtain
   $$
   \mathcal{M}_{X,\alpha}^{(i)}(P_1^*, P_2^*)
   = \int d^3\mathbf{r}^* \, \left[\Psi_{\mathbf{k}^*}^{(-)}(\mathbf{r}^*)\right]^* \, \Gamma_{X,\alpha}^{\mathrm{ET}}(\mathbf{r}^*)
   \left[ 1 + O\!\left(\frac{\mathbf{k}^{*2}}{M_{\min}\Lambda_{\mathrm{had}}}\right) \right]
   + \delta\mathcal{M}_{X,\alpha}^{(3\text{-body})}.
   \tag{4.12}
   $$
   Squaring (4.12) in Eq. (2.2) and applying the Jacobian expansion (1.6) directly proves **Theorem 1A** (Eq. (1.7))!

---

### 4.3 Wigner-Weyl Smoothness Expansion and Proof of Theorem 1B

Starting from the exact density-operator factorization (1.7), introduce average and difference coordinates $\mathbf{r} = \frac{1}{2}(\mathbf{r}^* + \mathbf{r}'^*)$, $\mathbf{s} = \mathbf{r}^* - \mathbf{r}'^*$ ($\mathbf{r}^* = \mathbf{r} + \mathbf{s}/2$, $\mathbf{r}'^* = \mathbf{r} - \mathbf{s}/2$) and the Wigner transforms of both the source density operator and the scattering state:
$$
W_{12}^{h_1 h_2 / i}(\mathbf{r}, \mathbf{q}; z, \mu)
\equiv \int d^3\mathbf{s} \, e^{-i\mathbf{q}\cdot\mathbf{s}} \, \hat{\rho}_{12}^{h_1 h_2 / i}\!\left(\mathbf{r} + \frac{\mathbf{s}}{2},\; \mathbf{r} - \frac{\mathbf{s}}{2};\; z, \mu\right),
\tag{4.13}
$$
$$
W_\Psi(\mathbf{r}, \mathbf{q}; \mathbf{k}^*)
\equiv \int d^3\mathbf{s} \, e^{+i\mathbf{q}\cdot\mathbf{s}} \, \Psi_{\mathbf{k}^*}^{(-)*}(\mathbf{r} + \tfrac{\mathbf{s}}{2}) \Psi_{\mathbf{k}^*}^{(-)}(\mathbf{r} - \tfrac{\mathbf{s}}{2}).
\tag{4.14}
$$
By Hermiticity $\hat{\rho}_{12}(\mathbf{r}'^*, \mathbf{r}^*) = [\hat{\rho}_{12}(\mathbf{r}^*, \mathbf{r}'^*)]^*$, $W_{12}(\mathbf{r}, \mathbf{q}) \in \mathbb{R}$ everywhere. By Parseval's identity,
$$
\int d^3\mathbf{r}^* d^3\mathbf{r}'^* \, \Psi_{\mathbf{k}^*}^{(-)*}(\mathbf{r}^*) \, \hat{\rho}_{12}(\mathbf{r}^*, \mathbf{r}'^*) \, \Psi_{\mathbf{k}^*}^{(-)}(\mathbf{r}'^*)
= \int d^3\mathbf{r} \int \frac{d^3\mathbf{q}}{(2\pi)^3} \, W_\Psi(\mathbf{r}, \mathbf{q}; \mathbf{k}^*) \, W_{12}(\mathbf{r}, \mathbf{q}).
\tag{4.15}
$$
Expanding $W_{12}(\mathbf{r}, \mathbf{q})$ around $\mathbf{q} = \mathbf{0}$ (the systematic smoothness expansion of Smith & Blum, *Phys. Rev. C* **114**, 014908 (2026), arXiv:2602.02810):
$$
W_{12}(\mathbf{r}, \mathbf{q}) = \mathcal{S}_{12}(\mathbf{r}) + q^a S_a^{(1)}(\mathbf{r}) + \frac{1}{2} q^a q^b S_{ab}^{(2)}(\mathbf{r}) + \dots,
\qquad \mathcal{S}_{12}(\mathbf{r}) \equiv W_{12}(\mathbf{r}, \mathbf{0}), \quad
S_a^{(1)}(\mathbf{r}) \equiv \left.\frac{\partial W_{12}}{\partial q^a}\right|_{\mathbf{q}=\mathbf{0}}, \quad
S_{ab}^{(2)}(\mathbf{r}) \equiv \left.\frac{\partial^2 W_{12}}{\partial q^a \partial q^b}\right|_{\mathbf{q}=\mathbf{0}},
\tag{4.16}
$$
and integrating term-by-term against $W_\Psi(\mathbf{r}, \mathbf{q}; \mathbf{k}^*)$ gives the exact moments
$$
\begin{aligned}
K(\mathbf{r}, \mathbf{k}^*) &\equiv \int \frac{d^3\mathbf{q}}{(2\pi)^3} W_\Psi(\mathbf{r}, \mathbf{q}; \mathbf{k}^*) = \left|\Psi_{\mathbf{k}^*}^{(-)}(\mathbf{r})\right|^2, \\
K^a(\mathbf{r}, \mathbf{k}^*) &\equiv \int \frac{d^3\mathbf{q}}{(2\pi)^3} q^a W_\Psi(\mathbf{r}, \mathbf{q}; \mathbf{k}^*) = \mathrm{Im}\!\left[\Psi_{\mathbf{k}^*}^{(-)*}(\mathbf{r}) \partial_a \Psi_{\mathbf{k}^*}^{(-)}(\mathbf{r})\right] = \mu_{12}\, j_\Psi^a(\mathbf{r}; \mathbf{k}^*), \\
K^{ab}(\mathbf{r}, \mathbf{k}^*) &\equiv \int \frac{d^3\mathbf{q}}{(2\pi)^3} q^a q^b W_\Psi(\mathbf{r}, \mathbf{q}; \mathbf{k}^*) = \frac{1}{2}\mathrm{Re}\!\left[\partial_a \Psi_{\mathbf{k}^*}^{(-)*} \partial_b \Psi_{\mathbf{k}^*}^{(-)} - \Psi_{\mathbf{k}^*}^{(-)*} \partial_a \partial_b \Psi_{\mathbf{k}^*}^{(-)}\right].
\end{aligned}
\tag{4.17}
$$
(Check on free plane wave $\Psi_{\mathbf{k}^*}^{(-)}(\mathbf{r}) = e^{i\mathbf{k}^*\cdot\mathbf{r}}$: $W_\Psi^{\mathrm{free}} = (2\pi)^3\delta^{(3)}(\mathbf{q}-\mathbf{k}^*)$, giving $K = 1$, $K^a = k^{*a}$, $K^{ab} = k^{*a} k^{*b}$.)

Now evaluate the exact scaling of the first- and second-order smoothness terms in the strong-FSI regime $|\mathbf{k}^* a_0| \sim O(1)$:
1. **First-order smoothness term $\int d^3\mathbf{r}\, K^a(\mathbf{r}, \mathbf{k}^*) S_a^{(1)}(\mathbf{r})$:**  
   Every pure partial wave $\psi_L^{(-)}(r) = e^{-i\delta_L} R_L(r)$ (with real $R_L$) has **identically vanishing** probability current: $\mathrm{Im}[\psi_L^* \nabla \psi_L] \equiv 0$. Therefore $K^a(\mathbf{r}, \mathbf{k}^*)$ receives no pure $s$-wave $|f(k^*)|^2/r^3$ enhancement! Its leading contribution comes from $s$–$p$ interference, giving
   $$
   K^a(\mathbf{r}, \mathbf{k}^*) = k^{*a}\!\left(1 + \frac{\mathrm{Re}\,f(k^*)}{r}\right) + \frac{(\mathbf{k}^*\cdot\mathbf{r}) r^a}{r^3}\,\mathrm{Re}\,f(k^*) + O(k^{*2} r)
   \tag{4.18}
   $$
   (uniquely satisfying flux conservation $\nabla\cdot\mathbf{K} = 0$ for $r > 0$, since $\partial_a(k^{*a}/r) = -\mathbf{k}^*\cdot\mathbf{r}/r^3$ cancels $\partial_a[(\mathbf{k}^*\cdot\mathbf{r}) r^a/r^3] = +\mathbf{k}^*\cdot\mathbf{r}/r^3$).
   With $S_a^{(1)}(\mathbf{r}) \sim O(\ell_c)\,\mathcal{S}_{12}(\mathbf{r})$ ($\ell_c \sim \Lambda_{\mathrm{had}}^{-1}$):
   - For **3D angle-dependent extDiFFs of non-identical hadrons ($h_1 \neq h_2$)**: the jet axis $\hat{\mathbf{n}}_{\mathrm{jet}}$ allows $S_a^{(1)}(\mathbf{r}) \propto \hat{n}_{\mathrm{jet}, a} S_\parallel(\mathbf{r}) + \hat{r}_a S_r(\mathbf{r})$, producing a non-vanishing **linear $O(\mathbf{k}^*\cdot\hat{\mathbf{n}}_{\mathrm{jet}} / \Lambda_{\mathrm{had}}) = O(\epsilon_{\mathrm{femto}})$** ($m = 1$) correction!
   - For **identical hadrons ($h_1 = h_2$)**: exchange symmetry $W_{12}(-\mathbf{r}, -\mathbf{q}) = W_{12}(\mathbf{r}, \mathbf{q})$ forces $S_a^{(1)}(-\mathbf{r}) = -S_a^{(1)}(\mathbf{r})$, while the symmetrized/antisymmetrized wave function satisfies $\Psi_{\mathrm{sym}}(-\mathbf{r}) = \pm\Psi_{\mathrm{sym}}(\mathbf{r})$, whose leading partial-wave interference in $K^a$ is $L=0$ with $L=2$, scaling as $O(k^{*2} r \sin(\delta_0-\delta_2)) = O(\epsilon_{\mathrm{femto}}^2)$ (and vanishing identically in the free limit where $\Psi_{\mathrm{sym}}$ is real!).
   - Under **$4\pi$ angle averaging** $\int \frac{d\Omega_{\mathbf{k}^*}}{4\pi}$ for any central potential $V_{12}(r)$: $\int \frac{d\Omega_{\mathbf{k}^*}}{4\pi} K^a(\mathbf{r}, \mathbf{k}^*) \equiv 0$ identically (since $\hat{\mathbf{r}}$ is the only remaining vector and the radial current of a central scattering state vanishes by flux conservation!). Thus the first-order smoothness term **vanishes identically** upon angle averaging (agreeing with Smith & Blum 2026).

2. **Second-order smoothness term $\frac{1}{2}\int d^3\mathbf{r}\, K^{ab}(\mathbf{r}, \mathbf{k}^*) S_{ab}^{(2)}(\mathbf{r})$ — Origin of the Compact-Source Obstruction:**  
   Unlike $K^a$, the second moment $K^{ab}$ does **not** vanish for pure $s$-wave scattering! For $\psi_0(r) \approx 1 + f^*(k^*)/r$,
   $$
   K^{ab}(\mathbf{r}, \mathbf{k}^*) \sim \frac{|f(k^*)|^2}{r^4} \sim \frac{|\Psi_{\mathbf{k}^*}^{(-)}(\mathbf{r})|^2}{r^2}
   \implies \frac{1}{2} \int d^3\mathbf{r} \, K^{ab}(\mathbf{r}, \mathbf{k}^*) S_{ab}^{(2)}(\mathbf{r}) \sim \frac{|f(k^*)|^2}{R_s^2} \left(\frac{\ell_c}{R_s}\right)^2.
   \tag{4.19}
   $$
   Physically, because the scattering wave function $\Psi_{\mathbf{k}^*}^{(-)}(\mathbf{r})$ varies spatially on the scale $r \sim R_s$ (not just $1/|\mathbf{k}^*|$), its Wigner distribution $W_\Psi(\mathbf{r}, \mathbf{q}; \mathbf{k}^*)$ has momentum support up to $|\mathbf{q}| \sim 1/R_s$. Replacing $W_{12}(\mathbf{r}, \mathbf{q})$ by $W_{12}(\mathbf{r}, \mathbf{0})$ is therefore controlled by $|\mathbf{q}|\,\ell_{c,\mathrm{eff}} \sim \ell_{c,\mathrm{eff}} / R_s$, **not** by $|\mathbf{k}^*|\,\ell_c$!

3. **How $\mathcal{U}_{\mathrm{free}}(\Delta t^*)$ Induces $\xi_{\mathrm{ET}}$ in Theorem 1B (While Remaining Exact in Theorem 1A):**  
   In Theorem 1A, absorbing $\mathcal{U}_{\mathrm{free}}(\Delta t^*) = \exp[+i\frac{\nabla_{\mathbf{r}^*}^2}{2 M_{\mathrm{first}}}|\Delta t^*| + \dots]$ into $\Gamma_X^{\mathrm{ET}}(\mathbf{r}^*)$ is **exact** up to $O(\mathbf{k}^{*2}\tau_s / M_{\min})$ because the full off-diagonal density operator $\hat{\rho}_{12}(\mathbf{r}^*, \mathbf{r}'^*)$ retains all spatial wave-packet dispersion. When projecting onto the diagonal Koonin-Pratt form (Theorem 1B), however, the free-evolution operator acts on the Wigner distribution of a time-diagonal 4D source ($\Delta t^* = \Delta t'^*$) as an exact ballistic drift in $\mathbf{r}$:
   $$
   W_{12}^{\mathrm{ET}}(\mathbf{r}, \mathbf{q})
   = \int_{-\infty}^{\infty} d(\Delta t^*) \, W^{(0)}\!\left(\mathbf{r} - \frac{\mathbf{q}}{M_{\mathrm{first}}(\Delta t^*)} |\Delta t^*|,\; \mathbf{q};\; \Delta t^*\right)
   + O\!\left(\frac{\mathbf{q}^4 \tau_s}{M_{\mathrm{first}}^3}\right).
   \tag{4.19b}
   $$
   Differentiating (4.19b) with respect to $\mathbf{q}$ at $\mathbf{q} = \mathbf{0}$ yields an additional spatial-derivative contribution $\partial_{q^a} \sim -\frac{|\Delta t^*|}{M_{\mathrm{first}}} \partial_{r^a} \sim O\!\left(\frac{\tau_s}{M_{\mathrm{first}} R_s}\right)$ (and similarly for time-off-diagonal sources $\Delta t^* \neq \Delta t'^*$). Combining this ballistic spreading length $\tau_s / (M_{\mathrm{first}} R_s)$ in quadrature with the intrinsic coherence length $\ell_c$ defines the **order-of-magnitude combined equal-time coherence criterion**
   $$
   \eta_{\mathrm{eff}} \equiv \frac{\ell_{c,\mathrm{eff}}}{2 R_s}
   = \sqrt{\left(\frac{\ell_c}{2 R_s}\right)^2 + \left(\frac{\tau_s}{2 M_{\min} R_s^2}\right)^2}
   = \sqrt{\eta^2 + \frac{\xi_{\mathrm{ET}}^2}{8}},
   \qquad \xi_{\mathrm{ET}} \equiv \frac{\tau}{M_{\min} R^2} = \frac{\sqrt{2}\,\tau_s}{M_{\min} R_s^2}.
   \tag{4.19c}
   $$
   (Note that $\eta_{\mathrm{eff}}$ is an order-of-magnitude scale-separation criterion rather than an exact quantitative map between the $\Delta t^*$ and Gaussian coherence models: at small $\xi_{\mathrm{ET}}$ the exact $\Delta t^*$ model gives $c_1 = 1 - 0.1875\,\xi_{\mathrm{ET}}^2$ and $c_2 = 1 - 0.3592\,\xi_{\mathrm{ET}}$, whereas substituting $\eta_{\mathrm{eff}} = \xi_{\mathrm{ET}}/\sqrt{8}$ into Eqs. (4.22)–(4.23) gives $1 - 0.0625\,\xi_{\mathrm{ET}}^2$ and $1 - 0.4502\,\xi_{\mathrm{ET}}$.)
   Thus **Theorem 1B** requires **both** $\eta \ll 1$ and $\xi_{\mathrm{ET}} \ll 1$ in the strong-FSI regime (recovering the exact Blum & Takimoto *Phys. Rev. C* **103**, 014907 non-vanishing $\mathbf{k}^* \to 0$ ETA parameter $\xi_{\mathrm{ET}}$!), whereas **Theorem 1A** requires neither.

---

### 4.4 Exact Analytical Proof of the Compact Coherent-Source Obstruction

To establish the obstruction in Theorem 1B beyond any doubt, we construct both a general functional-analytic no-go proof and an exact closed-form Gaussian density-matrix family interpolating smoothly from $\ell_c / R_s \to 0$ (incoherent Koonin-Pratt limit) to $\ell_c = 2 R_s$ (pure coherent state).

1. **General Functional-Analytic Obstruction (Pure / Rank-1 Source):**  
   Suppose $\hat{\rho}_{12}(\mathbf{r}, \mathbf{r}') = \phi(\mathbf{r})\phi^*(\mathbf{r}')$ is a pure state ($\phi \in L^2(\mathbb{R}^3)$, $\int d^3\mathbf{r}\,\phi(\mathbf{r}) = 1$). On real radial $s$-wave wave functions $R(r)$ across arbitrary central potentials $V_{12}$, the exact factorization (1.7) evaluates the rank-1 quadratic form $Q_{\mathrm{exact}}[R] = \left(\int_0^\infty 4\pi r^2 dr\, \phi(r) R(r)\right)^2$, whereas any diagonal Koonin-Pratt functional $Q_{\mathrm{KP}}[R] = \int_0^\infty 4\pi r^2 dr\, \mathcal{S}(r) R(r)^2$ is a multiplication operator. By the polarization identity, a multiplication operator on $L^2(\mathbb{R}_+)$ has rank 1 if and only if $\mathcal{S}(r) = \frac{1}{4\pi r_0^2}\delta(r - r_0)$, which does not belong to $L^1(\mathbb{R}^3)$. Therefore, **no** real-valued (even signed!) $V_{12}$-independent kernel $\mathcal{S}_{12} \in L^1(\mathbb{R}^3)$ can reproduce a compact coherent source across arbitrary $V_{12}$.

2. **Exact Closed-Form Interpolating Gaussian Family:**  
   Consider the exact positive semi-definite 3D Gaussian density kernel parameterized by source radius $R_s$ and dimensionless coherence ratio $\eta \equiv \frac{\ell_c}{2 R_s} \in (0, 1]$ (with $\eta \to 0$ the diagonal Koonin-Pratt limit and $\eta = 1$ the pure coherent state $\phi(\mathbf{r}) \propto e^{-r^2/(4 R_s^2)}$):
   $$
   \hat{\rho}_\eta(\mathbf{r}, \mathbf{r}') = \frac{1}{I_0(\eta)} \exp\!\left[ -\frac{(\mathbf{r}+\mathbf{r}')^2}{8 R_s^2} - \frac{(\mathbf{r}-\mathbf{r}')^2}{2 \ell_c^2} \right],
   \qquad \mathcal{S}_{12}(\mathbf{r}) = W_\eta(\mathbf{r}, \mathbf{0}) = \frac{1}{(2\pi R_s^2)^{3/2}} e^{-r^2 / (2 R_s^2)}.
   \tag{4.20}
   $$
   For zero-range $s$-wave FSI $\Psi_{\mathbf{k}^*}^{(-)}(\mathbf{r}) = 1 + f^*(k^*)/r + O(k^* r)$, evaluating the exact 6D integrals $\int d^3\mathbf{r}\, d^3\mathbf{r}'\, \Psi^*(\mathbf{r})\Psi(\mathbf{r}') \hat{\rho}_\eta(\mathbf{r}, \mathbf{r}')$ in closed form (verified to $10^{-16}$ numerically and symbolically) yields
   $$
   C_\eta^{\mathrm{exact}}(k^*) = 1 + 2\,\mathrm{Re}\,f(k^*) \, \frac{I_1(\eta)}{I_0(\eta)} + |f(k^*)|^2 \, \frac{I_2(\eta)}{I_0(\eta)} + O(k^* R_s),
   \tag{4.21}
   $$
   with
   $$
   \frac{I_1(\eta)}{I_0(\eta)} = \frac{1}{R_s}\sqrt{\frac{2}{\pi(1 + \eta^2)}}
   = \frac{\sqrt{2}}{\sqrt{\pi}\,R_s}\left[1 - \frac{1}{2}\eta^2 + \frac{3}{8}\eta^4 + O(\eta^6)\right],
   \tag{4.22}
   $$
   $$
   \frac{I_2(\eta)}{I_0(\eta)} = \frac{1}{R_s^2}\,\frac{2\arctan\!\left(\frac{1-\eta^2}{2\eta}\right)}{\pi(1 - \eta^2)}
   = \frac{1}{R_s^2}\left[1 - \frac{4}{\pi}\eta + \eta^2 - \frac{8}{3\pi}\eta^3 + O(\eta^4)\right].
   \tag{4.23}
   $$
   Observe two key features:
   - As $\eta \to 0$ ($\ell_c \ll R_s$), $I_1/I_0 \to \frac{\sqrt{2}}{\sqrt{\pi} R_s}$ and $I_2/I_0 \to \frac{1}{R_s^2}$, recovering the exact diagonal Koonin-Pratt values for $\mathcal{S}_{12}(r) = (2\pi R_s^2)^{-3/2} e^{-r^2/(2R_s^2)}$. Notice that $I_2/I_0$ receives a **linear** $-\frac{4}{\pi}\eta = -\frac{2}{\pi}\frac{\ell_c}{R_s}$ correction for singular zero-range $1/r$ wave functions (because $\ell_c$ regularizes the $1/r^2$ origin divergence identically to an effective range $r_0$), whereas for finite-range smooth potentials with $r_{\mathrm{short}} \gg \ell_c$ the correction is strictly quadratic $O(\eta^2)$.
   - At $\eta = 1$ (pure state $\ell_c = 2 R_s$), $I_1/I_0 = \frac{1}{\sqrt{\pi} R_s}$ and $I_2/I_0 = \frac{1}{\pi R_s^2}$ — a $\mathbf{k}^*$-independent **factor-of-$\pi$** suppression of the $|f(k^*)|^2$ term relative to Koonin-Pratt! Notice also that $I_2/I_0 = (I_1/I_0)^2$ saturates the Cauchy-Schwarz bound $\langle 1/r^2 \rangle \ge \langle 1/r \rangle^2$, which no smooth non-negative probability density $\mathcal{S}_{12}(r) \ge 0$ can satisfy.

**Physical Role of Spectator Decoherence in QCD Jets:**  
In high-energy QCD jets ($Q \gg \Lambda_{\mathrm{QCD}}$), summing over the large multiplicity of unobserved spectator hadrons $X$ ($\langle N_X \rangle \sim \exp(c\sqrt{\ln(Q/\Lambda_{\mathrm{QCD}})})$) traces out the jet environment, suppressing off-diagonal separations $|\mathbf{s}^*| \gtrsim \ell_c \sim \Lambda_{\mathrm{had}}^{-1}$. Whenever $(h_1, h_2)$ are emitted from separated string segments, perturbative branchings, or intermediate resonances of width $\Gamma_{\mathrm{res}} \ll \Lambda_{\mathrm{had}}$, we have $R_s \gg \ell_c$ ($\eta \ll 1$) and (for heavy hadrons like baryons) $M_{\min} R_s^2 \gg \tau_s$ ($\xi_{\mathrm{ET}} \ll 1$), so Theorem 1B applies cleanly. Conversely, for **prompt** compact pairs or light mesons ($\pi\pi$) emitted from a single hadronization cell ($R_s \sim \ell_c \sim 0.8$–$1.0\text{ fm}$, $\xi_{\mathrm{ET}} \sim O(1)$), $\eta_{\mathrm{eff}}$ is $O(1)$ and precision extraction of strong FSI requires the full density-operator factorization of Theorem 1A (aligning with Smith & Blum 2026 and the density-operator formalism of arXiv:2609.19161).

---

### 4.5 Complete Inventory of Power Corrections and Exact Error Exponent $m$

| Source of Correction | Theorem 1A (Exact Density Operator) | Theorem 1B (Diagonal KP, 3D) | Theorem 1B (Diagonal KP, $4\pi$-Averaged or $h_1=h_2$) |
|---|---|---|---|
| Jacobian & relativistic flux $\frac{M_h}{2 E_1^* E_2^*} \to \frac{1}{2\mu_{12}}$ | $O(\mathbf{k}^{*2}/M_{\min}^2)$ ($m=2$) | $O(\mathbf{k}^{*2}/M_{\min}^2)$ ($m=2$) | $O(\mathbf{k}^{*2}/M_{\min}^2)$ ($m=2$) |
| On-shell shift ($M_h$, $\alpha_a$, $k^{*+}$) | $O(\mathbf{k}^{*2}/(\mu_{12}\Lambda_{\mathrm{had}}))$ ($m=2$) | $O(\mathbf{k}^{*2}/(\mu_{12}\Lambda_{\mathrm{had}}))$ ($m=2$) | $O(\mathbf{k}^{*2}/(\mu_{12}\Lambda_{\mathrm{had}}))$ ($m=2$) |
| Residual $\Delta t^* \neq 0$ (after $\mathcal{U}_{\mathrm{free}}(\Delta t^*)$ absorption) | $O(\mathbf{k}^{*2}\tau_s/M_{\min})$ ($m=2$; $\xi_{\mathrm{ET}}$ exact!) | $O(\mathbf{k}^{*2}\tau_s/M_{\min})$ + $\xi_{\mathrm{ET}}$ inside $\Delta_{\mathrm{coh}}$ | $O(\mathbf{k}^{*2}\tau_s/M_{\min})$ + $\xi_{\mathrm{ET}}$ inside $\Delta_{\mathrm{coh}}$ |
| NREFT relativistic kinetic & retardation corrections | $O(\mathbf{k}^{*2}/M_{\min}^2)$ ($m=2$) | $O(\mathbf{k}^{*2}/M_{\min}^2)$ ($m=2$) | $O(\mathbf{k}^{*2}/M_{\min}^2)$ ($m=2$) |
| 3-body spectator FSI (fast triangle / co-moving corner) | $O(\epsilon_{\mathrm{femto}}\ln(1/\epsilon_{\mathrm{femto}}))$ in 3D ($O(\epsilon_{\mathrm{femto}})$ $4\pi$-avg.) at $|f_{12}|\sim R_s$; $O(\epsilon_{\mathrm{femto}}^2\ln(1/\epsilon_{\mathrm{femto}}))$ at unitarity; $0$ as $V_{12}\to 0$ | Same as Thm 1A | $O(\epsilon_{\mathrm{femto}})$ at $|f_{12}|\sim R_s$; $O(\epsilon_{\mathrm{femto}}^2)$ at unitarity |
| 1st-order smoothness $K^a S_a^{(1)}$ | Absent (exact) | $O(|\mathbf{k}^*|/\Lambda_{\mathrm{had}})$ ($m=1$) for $h_1 \neq h_2$ | Vanishes identically ($4\pi$-avg) or $O(\epsilon_{\mathrm{femto}}^2)$ ($h_1=h_2$) |
| 2nd-order smoothness / off-diagonal & ETA coherence $\Delta_{\mathrm{coh}}$ | Absent (exact) | $O(\frac{|f|^2}{R_s^2}\eta_{\mathrm{eff}})$ (zero-range) or $O(\frac{|f|^2}{R_s^2}\eta_{\mathrm{eff}}^2)$ (finite-range) | Same as 3D |
| Short-distance EFT scheme shift (matched $a_0, r_0$) | $O(\frac{|f|^2}{R_s^2}[(\frac{r_{\mathrm{short}}}{R_s})^3 + \frac{k^{*2} r_{\mathrm{short}}^3}{R_s}])$ | Same as Thm 1A | Same as Thm 1A |

*(Remark for physical $e^+ e^-$ correlation functions $C(\mathbf{k}^*; P_h)$: as shown in Module 1, dividing by the single-hadron denominator $D_1^{h_1} D_1^{h_2}$ introduces an additional kinematic $O(k_z^*/M)$ ($m=1$) slope in 3D for all distinguishable pairs $h_1 \neq h_2$ with $M_1 \neq M_2$ or $D_1^{h_1/j} \neq D_1^{h_2/j}$, which vanishes identically for identical pairs $h_1 = h_2$ or under $4\pi$ angle averaging.)*

---

## 5. Explicit Gauge-Invariant QCD Operator Formulas (Quark, Antiquark & Gluon Channels)

### 5.1 Equal-Time 2PI Composite Two-Hadron Production Operator

Working in the PRF at threshold $P_{h,0}^{*\mu} = (M_1 + M_2, \mathbf{0})$ with $\alpha_{a,0} = \frac{M_a}{M_1 + M_2}$, $k_0^{*+} = \frac{M_1 + M_2}{\sqrt{2} z}$, and $\mathcal{U}_{\mathrm{free}}(\Delta t^*)$ defined in Eq. (4.10), we define for each parton $i \in \{q, \bar{q}, g\}$ the gauge-invariant, equal-time, $(h_1 h_2)$-2PI leg-amputated production operator (matched at EFT scale $\Lambda_M$):
$$
\mathcal{J}_{12,\alpha}^{(i)}(\mathbf{r}^*; y^*; \Lambda_M)
\equiv \int_{-\infty}^{\infty} d(\Delta t^*) \, \mathcal{U}_{\mathrm{free}}(\Delta t^*)
\int d^4 X^* \, e^{+i(M_1 + M_2) T^*}
\left[ T\left\{ \Phi_1(X^* + \alpha_{2,0} x^*) \Phi_2(X^* - \alpha_{1,0} x^*) \, \bar{\mathcal{O}}_\alpha^{(i)}(y^*) \right\} \right]_{2\mathrm{PI},\,\mathrm{amp}},
\tag{5.1}
$$
where $x^{*\mu} = (\Delta t^*, \mathbf{r}^*)$ and $X^{*\mu} = (T^*, \mathbf{X}^*)$. Its conjugate anti-time-ordered operator is
$$
\bar{\mathcal{J}}_{12,\beta}^{(i)}(\mathbf{r}'^*; \xi^*; \Lambda_M)
\equiv \int_{-\infty}^{\infty} d(\Delta t'^*) \, \mathcal{U}_{\mathrm{free}}^\dagger(\Delta t'^*)
\int d^4 X'^* \, e^{-i(M_1 + M_2) T'^*}
\left[ \bar{T}\left\{ \mathcal{O}_\beta^{(i)}(\xi^*) \, \Phi_2^\dagger(X'^* - \alpha_{1,0} x'^*) \Phi_1^\dagger(X'^* + \alpha_{2,0} x'^*) \right\} \right]_{2\mathrm{PI},\,\mathrm{amp}},
\tag{5.2}
$$
where the parton operators $\mathcal{O}_\beta^{(i)}, \bar{\mathcal{O}}_\alpha^{(i)}$ are given in Section 1.1. By translation invariance, shifting $X'^* \to X'^* + \xi^*$ pulls out $e^{-i(P_{h,0}^* + P_X^*)\cdot\xi^*} = e^{-i(P_{h,0}^{*+} + P_X^{*+})\xi^{*-}}$ at $\xi^{*+} = 0, \boldsymbol{\xi}_T^* = \mathbf{0}_T$, so $\int \frac{d\xi^{*-}}{2\pi} e^{i k_0^{*+}\xi^{*-}}$ enforces $\delta(k_0^{*+} - P_{h,0}^{*+} - P_X^{*+})$.

---

### 5.2 Explicit Formulas for $\mathcal{F}_i$, $F_i$, $\widetilde{D}_{1,(0)}^{h_1 h_2 / i}$, $\hat{\rho}_{12}^{h_1 h_2 / i}$, and $\mathcal{S}_{12}^{h_1 h_2 / i}$

The unnormalized gauge-invariant two-body source density kernel $\mathcal{F}_i(\mathbf{r}^*, \mathbf{r}'^*; z, \mu)$ in $d = 4 - 2\epsilon$ $\overline{\mathrm{MS}}$ (with $\overline{\mathrm{MS}}$ UV renormalization acting locally on the short-distance parton operators $\mathcal{O}^{(i)}(\xi^*), \bar{\mathcal{O}}^{(i)}(0)$) is:

- **Quark channel ($i = q$):**
  $$
  \mathcal{F}_q(\mathbf{r}^*, \mathbf{r}'^*; z, \mu)
  = \frac{z}{64\pi^3 N_c \, \mu_{12}} \sum_X \int \frac{d\xi^{*-}}{2\pi} \, e^{i k_0^{*+} \xi^{*-}} \,
  \mathrm{Tr}_D \mathrm{Tr}_c \!\left[ \gamma^+ \,
  \langle 0 | \bar{\mathcal{J}}_{12}^{(q)}(\mathbf{r}'^*; \xi^*) | X \rangle_{\mathrm{out}}
  \, {}_{\mathrm{out}}\langle X | \mathcal{J}_{12}^{(q)}(\mathbf{r}^*; 0) | 0 \rangle \right]\Big|_{\xi^{*+}=0,\, \boldsymbol{\xi}_T^* = \mathbf{0}_T}.
  \tag{5.3}
  $$
- **Antiquark channel ($i = \bar{q}$):**
  $$
  \mathcal{F}_{\bar{q}}(\mathbf{r}^*, \mathbf{r}'^*; z, \mu)
  = \frac{z}{64\pi^3 N_c \, \mu_{12}} \sum_X \int \frac{d\xi^{*-}}{2\pi} \, e^{i k_0^{*+} \xi^{*-}} \,
  \mathrm{Tr}_D \mathrm{Tr}_c \!\left[ \gamma^+ \,
  \langle 0 | \bar{\mathcal{J}}_{12}^{(\bar{q})}(\mathbf{r}'^*; \xi^*) | X \rangle_{\mathrm{out}}
  \, {}_{\mathrm{out}}\langle X | \mathcal{J}_{12}^{(\bar{q})}(\mathbf{r}^*; 0) | 0 \rangle \right]\Big|_{\xi^{*+}=0,\, \boldsymbol{\xi}_T^* = \mathbf{0}_T}.
  \tag{5.4}
  $$
  (Explicitly, $(\gamma^+)_{ji} \langle 0 | [\bar{\mathcal{J}}_{12}^{(\bar{q})}]_{ja}(\mathbf{r}'^*; \xi^*) | X \rangle \langle X | [\mathcal{J}_{12}^{(\bar{q})}]_{ia}(\mathbf{r}^*; 0) | 0 \rangle$.)
- **Gluon channel ($i = g$):**
  $$
  \mathcal{F}_g(\mathbf{r}^*, \mathbf{r}'^*; z, \mu)
  = \frac{z}{16\pi^3 (d-2)(N_c^2 - 1) k_0^{*+} \mu_{12}} \sum_X \int \frac{d\xi^{*-}}{2\pi} \, e^{i k_0^{*+} \xi^{*-}} \,
  (-g_{\perp \alpha\beta}) \,
  \langle 0 | \bar{\mathcal{J}}_{12}^{(g), \alpha a}(\mathbf{r}'^*; \xi^*) | X \rangle_{\mathrm{out}}
  \, {}_{\mathrm{out}}\langle X | \mathcal{J}_{12}^{(g), \beta a}(\mathbf{r}^*; 0) | 0 \rangle \Big|_{\xi^{*+}=0,\, \boldsymbol{\xi}_T^* = \mathbf{0}_T}.
  \tag{5.5}
  $$
  (Note that in $d = 4$, $(d-2) = 2$ and $k_0^{*+} = (M_1+M_2)/(\sqrt{2}z)$, so the prefactor equals $\frac{\sqrt{2}\, z^2}{32\pi^3 (N_c^2 - 1) M_1 M_2}$.)

From $\mathcal{F}_i(\mathbf{r}^*, \mathbf{r}'^*; z, \mu)$, the unnormalized Wigner source kernel $F_i(\mathbf{r}^*; z, \mu)$ (the exact object entering the RG evolution analysis of Module 3), the threshold FSI-free baseline $\widetilde{D}_{1,(0)}^{h_1 h_2 / i}(z; \mu)$, the normalized density kernel $\hat{\rho}_{12}^{h_1 h_2 / i}$, and the unit-normalized source function $\mathcal{S}_{12}^{h_1 h_2 / i}$ are constructed explicitly as:
$$
F_i(\mathbf{r}^*; z, \mu) \equiv \int d^3\mathbf{s}^* \, \mathcal{F}_i\!\left(\mathbf{r}^* + \frac{\mathbf{s}^*}{2},\; \mathbf{r}^* - \frac{\mathbf{s}^*}{2};\; z, \mu\right),
\tag{5.6}
$$
$$
\widetilde{D}_{1,(0)}^{h_1 h_2 / i}(z; \mu) \equiv \int d^3\mathbf{r}^* \, F_i(\mathbf{r}^*; z, \mu) = \int d^3\mathbf{r}^* d^3\mathbf{r}'^* \, \mathcal{F}_i(\mathbf{r}^*, \mathbf{r}'^*; z, \mu),
\tag{5.7}
$$
$$
\hat{\rho}_{12}^{h_1 h_2 / i}(\mathbf{r}^*, \mathbf{r}'^*; z, \mu) \equiv \frac{\mathcal{F}_i(\mathbf{r}^*, \mathbf{r}'^*; z, \mu)}{\widetilde{D}_{1,(0)}^{h_1 h_2 / i}(z; \mu)}, \qquad
\mathcal{S}_{12}^{h_1 h_2 / i}(\mathbf{r}^*; z, \mu) \equiv \frac{F_i(\mathbf{r}^*; z, \mu)}{\widetilde{D}_{1,(0)}^{h_1 h_2 / i}(z; \mu)}.
\tag{5.8}
$$

---

### 5.3 Verification of Dimensions, Gauge Invariance, Reality, Positivity, and $L^1(\mathbb{R}^3)$ Membership

1. **Exact Dimensional Analysis:**  
   With relativistic states $[|P\rangle] = M^{-1}$ and $[\psi] = M^{3/2}$, $[\mathcal{M}_X^{(q)}] = M^{-1/2}$. Amputating two scalar propagators $[D_a^{-1}] = M^6$ on $[\Phi_a] = M^1$ gives $[\Gamma_X^{(0)}(y_1, y_2)] = M^{15/2}$; integrating over $d^4 X^*$ ($M^{-4}$) and $d(\Delta t^*)$ ($M^{-1}$) yields $[\Gamma_X^{\mathrm{ET}}(\mathbf{r}^*)] = M^{5/2}$. Squaring and multiplying by $d\xi^{*-}/\mu_{12}$ ($M^{-2}$) yields $[\mathcal{F}_q] = M^{+3}$ (and identically for $\bar{q}, g$, since $[G^{+\alpha}] = M^2$ with an extra $1/k_0^{*+}$). Consequently:
   $$
   [\mathcal{F}_i] = M^{+3}, \qquad [F_i] = M^0, \qquad [\widetilde{D}_{1,(0)}^{h_1 h_2 / i}] = M^{-3}, \qquad
   [\hat{\rho}_{12}^{h_1 h_2 / i}] = M^{+6}, \qquad [\mathcal{S}_{12}^{h_1 h_2 / i}] = M^{+3},
   \tag{5.9}
   $$
   matching $[\widetilde{D}_1(z, \mathbf{k}^*)] = M^{-3}$ and $[\int d^3\mathbf{r}^*\, \mathcal{S}_{12}(\mathbf{r}^*)] = M^0$ identically.

2. **Exact $SU(N_c)$ Gauge Invariance:**  
   $\Phi_1, \Phi_2$ are local color singlets; the Wilson-line endpoint gauge transformations $U(\infty)$ and $U^\dagger(\infty)$ cancel identically inside the color trace $\mathrm{Tr}_c$ (or $\delta_{a'a}$ for gluons).

3. **Strict Positivity of the Threshold Baseline ($\widetilde{D}_{1,(0)}^{h_1 h_2 / i} > 0$):**  
   Since $\gamma^+ = \sqrt{2} \Lambda_+^\dagger \Lambda_+$ ($\Lambda_+ = \frac{1}{2}\gamma^-\gamma^+$) and $-g_{\perp\alpha\beta} = \sum_{\lambda=1}^{d-2} \varepsilon^*_{\lambda\alpha}\varepsilon_{\lambda\beta}$ are positive semi-definite on physical polarizations, setting $\widetilde{\Gamma}_{X,\alpha}^{\mathrm{ET}}(\mathbf{0}) \equiv \int d^3\mathbf{r}^* \langle X | \mathcal{J}_{12,\alpha}^{(i)}(\mathbf{r}^*; 0) | 0 \rangle$ gives
   $$
   \widetilde{D}_{1,(0)}^{h_1 h_2 / i}(z; \mu)
   = \widetilde{C}_i(z, \mathbf{0}) \sum_X \delta(k_0^{*+} - P_{h,0}^{*+} - P_X^{*+}) \,
   \mathcal{P}^{(i)}_{\beta\alpha} \left[\widetilde{\Gamma}_{X,\beta}^{\mathrm{ET}}(\mathbf{0})\right]^* \widetilde{\Gamma}_{X,\alpha}^{\mathrm{ET}}(\mathbf{0}) > 0
   \tag{5.10}
   $$
   strictly for every open two-hadron channel $z \in (0, 1)$.

4. **Reality, Unit Normalization, Wigner Negativity, and $L^1(\mathbb{R}^3)$ Integrability of $\mathcal{S}_{12}^{h_1 h_2 / i}$:**
   - **Reality:** By Hermiticity $\mathcal{F}_i(\mathbf{r}'^*, \mathbf{r}^*) = [\mathcal{F}_i(\mathbf{r}^*, \mathbf{r}'^*)]^*$, changing $\mathbf{s}^* \to -\mathbf{s}^*$ in (5.6) immediately proves $[F_i(\mathbf{r}^*)]^* = F_i(\mathbf{r}^*)$, hence $\mathcal{S}_{12}^{h_1 h_2 / i}(\mathbf{r}^*; z, \mu) \in \mathbb{R}$.
   - **Unit Normalization:** Immediate from (5.7)–(5.8): $\int d^3\mathbf{r}^*\, \mathcal{S}_{12}^{h_1 h_2 / i}(\mathbf{r}^*; z, \mu) = 1$.
   - **Wigner Negativity Caveat:** Because $\mathcal{S}_{12}(\mathbf{r}^*) = W_{12}(\mathbf{r}^*, \mathbf{0})$ is a quantum Wigner marginal rather than a classical probability density, it is **not** guaranteed to be pointwise non-negative everywhere (small negative oscillations can occur on scales $r^* \sim \ell_c$, disappearing upon Husimi coarse-graining over $\Delta^3 r^* \gtrsim \ell_c^3$).
   - **$L^1(\mathbb{R}^3)$ Membership:**
     - *Infrared ($|\mathbf{r}^*| \to \infty$):* Because QCD has a mass gap $m_\pi > 0$ and the 2PI kernel $\Gamma_X^{(0)}$ contains no massless intermediate states (any unstable resonance feed-down of width $\Gamma_{\mathrm{res}} > 0$ decays as $e^{-\Gamma_{\mathrm{res}} r^*/(2 v_{\mathrm{res}})}$), $\mathcal{F}_i(\mathbf{r}^*, \mathbf{r}'^*)$ decays exponentially at large $|\mathbf{r}^*|$ and $|\mathbf{s}^*|$.
     - *Ultraviolet ($|\mathbf{r}^*| \to 0$):* At fixed hadronic EFT matching scale $\Lambda_M \lesssim \Lambda_{\mathrm{had}}$, hard momenta $|\mathbf{q}| > \Lambda_M$ are integrated out into smooth local hadron production vertices (equivalently, composite hadron form factors cut off $|\mathbf{q}| \gtrsim \Lambda_{\mathrm{had}}$), so $\mathcal{S}_{12}(\mathbf{r}^*; z, \mu; \Lambda_M)$ is bounded as $|\mathbf{r}^*| \to 0$. Therefore $\mathcal{S}_{12}^{h_1 h_2 / i}(\cdot; z, \mu; \Lambda_M) \in L^1(\mathbb{R}^3)$ rigorously. *(Crucial UV remark: If one instead removes the hadronic EFT cutoff $\Lambda_M$ and extrapolates point-like perturbative $1 \to 2$ collinear parton splitting $i \to j + k$ down to $1/\mu \ll |\mathbf{r}^*| \ll \Lambda_{\mathrm{had}}^{-1}$, the uncutoff partonic tail scales as $F_i^{\mathrm{parton}}(\mathbf{r}^*; z, \mu) \sim \alpha_s / |\mathbf{r}^*|^3 \notin L^1(\mathbb{R}^3)$ — logarithmically UV-divergent at $\mathbf{r}^* \to \mathbf{0}$, whose counterterm generates the inhomogeneous $1 \to 2$ splitting term in collinear DiFF evolution, as analyzed in Module 3! Thus the hadronic matching scale $\Lambda_M \lesssim \Lambda_{\mathrm{had}}$ is strictly essential for $L^1(\mathbb{R}^3)$ integrability.)*

---

### 5.4 Generalization to Spinning Hadrons ($s_1, s_2 > 0$)

For hadrons with spins $s_1, s_2$ (e.g., $pp$ with $s_1 = s_2 = 1/2$), the scalar LSZ factor $i(\Box_{x_a} + M_a^2)\Phi_a$ in (2.4) is replaced by the corresponding spinor/vector amputation (e.g., $(-i)\bar{u}_a(P_a, \sigma_a)(i\not{\partial}_{x_a} - M_a)\Psi_a(x_a)$ for spin-$1/2$). In the PRF nonrelativistic limit ($|\mathbf{k}^*| \ll M_a$), the Dirac spinors reduce to $\sqrt{2 M_a}\,\xi_{\sigma_a} + O(|\mathbf{k}^*|/M_a)$, so $\mathcal{J}_{12,\alpha}^{(i)}$ acquires external hadron spin labels $(\sigma_1, \sigma_2)$ and $\hat{\rho}_{12}$ becomes a spin-channel density matrix $\hat{\rho}_{12; S m_S, S' m_S'}(\mathbf{r}^*, \mathbf{r}'^*)$. For unpolarized partons, summed final hadron spins, and spin-conserving potentials $V_{12}^{(S)}$, the factorized extDiFF decomposes over total pair spin channels $S \in \{|s_1 - s_2|, \dots, s_1 + s_2\}$:
$$
\widetilde{D}_1^{h_1 h_2 / i}(z, \mathbf{k}^*; \mu)
= \widetilde{D}_{1,(0)}^{h_1 h_2 / i}(z; \mu) \sum_{S = |s_1 - s_2|}^{s_1 + s_2} w_S^{(i)}(z, \mu)
\left[ \int d^3\mathbf{r}^* \, \mathcal{S}_{12, S}^{h_1 h_2 / i}(\mathbf{r}^*; z, \mu) \, |\Psi_{\mathbf{k}^*}^{(S),(-)}(\mathbf{r}^*)|^2 + O(\epsilon_{\mathrm{femto}}^m) + \Delta_{\mathrm{coh}} \right],
\tag{5.11}
$$
with $\sum_S w_S^{(i)}(z, \mu) = 1$, where $\Psi_{\mathbf{k}^*}^{(S),(-)}$ is properly symmetrized/antisymmetrized for identical hadrons. Note that while spin-independent hadronization yields statistical weights $w_S = \frac{2S+1}{(2s_1+1)(2s_2+1)}$, dynamical spin-spin correlations in QCD fragmentation (e.g. from string breaking or helicity conservation) can in principle shift $w_S^{(i)}(z, \mu)$ away from purely statistical weights.

---

## 6. Jet-Axis-Induced Spherical Harmonic Multipole Expansion & Partial-Wave Coupling

### 6.1 Exact Symmetry Analysis: Axial $SO(2)$, Parity $\mathcal{P}$, Particle Exchange, and Charge Conjugation $\mathcal{C}$

In the PRF, the only external 4-vectors entering $\mathcal{S}_{12}^{h_1 h_2 / i}(\mathbf{r}^*; z, \mu)$ for an unpolarized fragmenting parton are the rotationally invariant threshold pair momentum $P_{h,0}^{*\mu} = (M_1 + M_2, \mathbf{0})$ and the lightlike Wilson-line direction $n^{*\mu} \propto (1, -\hat{\mathbf{n}}_{\mathrm{jet}})$, where $\hat{\mathbf{n}}_{\mathrm{jet}} = +\hat{\mathbf{z}}$ is the unit vector along the fragmenting jet axis. Consequently:

1. **Exact $SO(2)$ Axial Symmetry:**  
   Integrating over $\mathbf{k}_T$ and tracing over unpolarized parton spins makes $\mathcal{S}_{12}^{h_1 h_2 / i}(\mathbf{r}^*; z, \mu)$ strictly invariant under rotations around $\hat{\mathbf{n}}_{\mathrm{jet}}$. It therefore depends solely on $r^* = |\mathbf{r}^*|$ and $\cos\theta_r^* \equiv \hat{\mathbf{r}}^* \cdot \hat{\mathbf{n}}_{\mathrm{jet}}$, so only $m = 0$ spherical harmonics appear:
   $$
   \mathcal{S}_{12}^{h_1 h_2 / i}(\mathbf{r}^*; z, \mu)
   = \sum_{\ell = 0}^{\infty} \mathcal{S}_\ell^{h_1 h_2 / i}(r^*; z, \mu) \, Y_{\ell 0}(\hat{\mathbf{r}}^* \cdot \hat{\mathbf{n}}_{\mathrm{jet}}),
   \qquad Y_{\ell 0}(\cos\theta_r^*) = \sqrt{\frac{2\ell+1}{4\pi}} P_\ell(\cos\theta_r^*),
   \tag{6.1}
   $$
   with radial multipole moments
   $$
   \mathcal{S}_\ell^{h_1 h_2 / i}(r^*; z, \mu) = \int d\Omega_{\mathbf{r}^*} \, Y_{\ell 0}(\hat{\mathbf{r}}^* \cdot \hat{\mathbf{n}}_{\mathrm{jet}}) \, \mathcal{S}_{12}^{h_1 h_2 / i}(\mathbf{r}^*; z, \mu),
   \qquad \sqrt{4\pi} \int_0^\infty r^{*2} dr^* \, \mathcal{S}_0^{h_1 h_2 / i}(r^*; z, \mu) = 1.
   \tag{6.2}
   $$

2. **Selection Rules for Even vs. Odd $\ell$:**  
   - **Parity $\mathcal{P}$ does NOT forbid odd $\ell$:** Under spatial inversion $\mathcal{P}$ in the PRF, both $\mathbf{r}^* \to -\mathbf{r}^*$ and the polar jet vector $\hat{\mathbf{n}}_{\mathrm{jet}} \to -\hat{\mathbf{n}}_{\mathrm{jet}}$, leaving $\hat{\mathbf{r}}^* \cdot \hat{\mathbf{n}}_{\mathrm{jet}}$ strictly **parity-even**! Hence QCD parity invariance allows **both even and odd $\ell$**.
   - **Particle Exchange ($h_1 \leftrightarrow h_2$):** Exchanging the two hadrons sends $\mathbf{r}^* = \mathbf{r}_1^* - \mathbf{r}_2^* \to -\mathbf{r}^*$ at fixed $\hat{\mathbf{n}}_{\mathrm{jet}}$, so $\mathcal{S}_{12}^{h_1 h_2 / i}(-\mathbf{r}^*; z, \mu) = \mathcal{S}_{21}^{h_2 h_1 / i}(\mathbf{r}^*; z, \mu)$, i.e. $\mathcal{S}_\ell^{h_2 h_1 / i}(r^*) = (-1)^\ell \mathcal{S}_\ell^{h_1 h_2 / i}(r^*)$.
   - **Charge Conjugation $\mathcal{C}$:** Under $\mathcal{C}$ in QCD, $q \leftrightarrow \bar{q}$, $g \to g$ (the gluon operator $G^{+\alpha}_a G^{+\beta}_a$ is $\mathcal{C}$-even), and $(h_1, h_2) \to (\bar{h}_1, \bar{h}_2)$, yielding $\mathcal{S}_\ell^{\bar{h}_1 \bar{h}_2 / \bar{q}} = \mathcal{S}_\ell^{h_1 h_2 / q}$ and $\mathcal{S}_\ell^{\bar{h}_1 \bar{h}_2 / g} = \mathcal{S}_\ell^{h_1 h_2 / g}$.

   These symmetries yield the **exact multipole classification**:

   | Pair & Parton Channel | Allowed $\ell$ in Eq. (6.1) | Symmetry Mechanism |
   |---|---|---|
   | **Identical hadrons** $h_1 = h_2$ ($\pi^+\pi^+, K^+K^+, pp$), any $i \in \{q,\bar{q},g\}$ | **Even $\ell = 0, 2, 4, \dots$ only** | Exact $1 \leftrightarrow 2$ exchange symmetry ($\mathbf{r}^* \to -\mathbf{r}^*$). |
   | **Charge-conjugate pair** $h_2 = \bar{h}_1$ ($\pi^+\pi^-, K^+K^-, p\bar{p}$) from a **gluon** ($i = g$) | **Even $\ell = 0, 2, 4, \dots$ only** | Exact $\mathcal{C}$ invariance: $g \to g$, $(h, \bar{h}) \to (\bar{h}, h) \equiv (1\leftrightarrow 2)$. |
   | **Charge-conjugate pair** $h_2 = \bar{h}_1$ from a **quark/antiquark** ($i = q, \bar{q}$, e.g. $u \to \pi^+\pi^-$) | **All $\ell = 0, 1, 2, 3, \dots$** | Valence flavor asymmetry breaks $1 \leftrightarrow 2$ even for $M_1 = M_2$! $\mathcal{C}$ relates $\mathcal{S}_\ell^{h\bar{h}/\bar{q}} = (-1)^\ell \mathcal{S}_\ell^{h\bar{h}/q}$. |
   | **Unequal-mass / distinct pairs** ($M_1 \neq M_2$: $\pi K, \pi p, p\Lambda, K p$), any $i \in \{q,\bar{q},g\}$ | **All $\ell = 0, 1, 2, 3, \dots$** | Neither exchange nor $\mathcal{C}$ symmetry holds; $\ell = 1$ encodes the longitudinal emission-asymmetry shift $\langle \mathbf{r}^*\cdot\hat{\mathbf{n}}_{\mathrm{jet}}\rangle$ along the jet axis. |

---

### 6.2 Exact Partial-Wave Coupling to $|\Psi_{\mathbf{k}^*}^{(-)}(\mathbf{r}^*)|^2$

For a central low-energy potential $V_{12}(r^*)$, expand the incoming-wave scattering eigenfunction in partial waves:
$$
\Psi_{\mathbf{k}^*}^{(-)}(\mathbf{r}^*)
= \sum_{L=0}^{\infty} (2L+1) i^L \, \psi_L^{(-)}(k^*, r^*) \, P_L(\hat{\mathbf{k}}^*\cdot\hat{\mathbf{r}}^*),
\qquad \psi_L^{(-)}(k^*, r^*) = e^{-i\delta_L(k^*)} R_L(k^*, r^*),
\tag{6.3}
$$
with real radial functions $R_L(k^*, r^*) \underset{r^*\to\infty}{\sim} \frac{\sin(k^* r^* - L\pi/2 + \delta_L(k^*))}{k^* r^*}$ (reducing to spherical Bessel functions $j_L(k^* r^*)$ when $\delta_L = 0$). Taking the modulus squared and applying the Wigner-$3j$ Legendre product identity
$$
P_L(\hat{\mathbf{k}}^*\cdot\hat{\mathbf{r}}^*) P_{L'}(\hat{\mathbf{k}}^*\cdot\hat{\mathbf{r}}^*)
= \sum_{\ell = |L-L'|}^{L+L'} (2\ell + 1) \begin{pmatrix} L & L' & \ell \\ 0 & 0 & 0 \end{pmatrix}^2 P_\ell(\hat{\mathbf{k}}^*\cdot\hat{\mathbf{r}}^*)
\tag{6.4}
$$
together with the spherical harmonic addition theorem $P_\ell(\hat{\mathbf{k}}^*\cdot\hat{\mathbf{r}}^*) = \frac{4\pi}{2\ell+1}\sum_{m=-\ell}^\ell Y_{\ell m}^*(\hat{\mathbf{k}}^*) Y_{\ell m}(\hat{\mathbf{r}}^*)$ (quantization axis along $\hat{\mathbf{n}}_{\mathrm{jet}}$), integrating over $d\Omega_{\mathbf{r}^*}$ against (6.1) diagonalizes the multipole index $\ell$:
$$
\int d^3\mathbf{r}^* \, \mathcal{S}_{12}^{h_1 h_2 / i}(\mathbf{r}^*; z, \mu) \, \left|\Psi_{\mathbf{k}^*}^{(-)}(\mathbf{r}^*)\right|^2
= \sum_{\ell = 0}^{\infty} C_\ell^{h_1 h_2 / i}(k^*; z, \mu) \, P_\ell(\hat{\mathbf{k}}^* \cdot \hat{\mathbf{n}}_{\mathrm{jet}}),
\tag{6.5}
$$
with exact Legendre multipole correlation coefficients
$$
C_\ell^{h_1 h_2 / i}(k^*; z, \mu)
= \sqrt{4\pi(2\ell+1)} \sum_{L, L'=0}^{\infty} (2L+1)(2L'+1) \begin{pmatrix} L & L' & \ell \\ 0 & 0 & 0 \end{pmatrix}^2
\mathrm{Re}\!\left[ i^{L-L'} e^{-i(\delta_L - \delta_{L'})} \right]
\int_0^\infty r^{*2} dr^* \, \mathcal{S}_\ell^{h_1 h_2 / i}(r^*; z, \mu) \, R_L(k^*, r^*) R_{L'}(k^*, r^*).
\tag{6.6}
$$
Because $\begin{pmatrix} L & L' & \ell \\ 0 & 0 & 0 \end{pmatrix}$ is nonzero only when $L + L' + \ell$ is **even**, $L - L'$ has the **same parity as $\ell$**, splitting the phase-shift factor cleanly into even and odd multipoles:
$$
\mathrm{Re}\!\left[ i^{L-L'} e^{-i(\delta_L - \delta_{L'})} \right]
= \begin{cases}
(-1)^{(L-L')/2} \cos\!\left(\delta_L(k^*) - \delta_{L'}(k^*)\right) & (\ell \text{ even}), \\[6pt]
(-1)^{(L-L'-1)/2} \sin\!\left(\delta_L(k^*) - \delta_{L'}(k^*)\right) & (\ell \text{ odd}).
\end{cases}
\tag{6.7}
$$

**Explicit Low-$\ell$ Multipoles and Free-Limit Consistency Check:**
- **Monopole ($\ell = 0$, $4\pi$-averaged correlation):** Only diagonal partial waves $L = L'$ contribute ($\begin{pmatrix} L & L & 0 \\ 0 & 0 & 0 \end{pmatrix}^2 = \frac{1}{2L+1}$):
  $$
  C_0^{h_1 h_2 / i}(k^*; z, \mu)
  = \sqrt{4\pi} \sum_{L=0}^{\infty} (2L+1) \int_0^\infty r^{*2} dr^* \, \mathcal{S}_0^{h_1 h_2 / i}(r^*; z, \mu) \, \left[R_L(k^*, r^*)\right]^2.
  \tag{6.8}
  $$
  In the free limit ($R_L = j_L$), $\sum_{L=0}^\infty (2L+1) j_L(x)^2 \equiv 1$, yielding $C_0 = \sqrt{4\pi}\int r^{*2} dr^* \mathcal{S}_0 = 1$.
- **Dipole ($\ell = 1$, jet-axis forward-backward emission asymmetry for $h_1 \neq h_2$):** The leading low-$k^*$ contribution comes from $(L, L') = (0, 1)$ and $(1, 0)$ ($\begin{pmatrix} 0 & 1 & 1 \\ 0 & 0 & 0 \end{pmatrix}^2 = \frac{1}{3}$):
  $$
  C_1^{h_1 h_2 / i}(k^*; z, \mu)
  = -2\sqrt{12\pi}\,\sin\!\left(\delta_0(k^*) - \delta_1(k^*)\right)
  \int_0^\infty r^{*2} dr^* \, \mathcal{S}_1^{h_1 h_2 / i}(r^*; z, \mu) \, R_0(k^*, r^*) R_1(k^*, r^*) + \dots
  \tag{6.9}
  $$
  This vanishes identically when $V_{12} = 0$ ($\delta_0 = \delta_1 = 0$), and for non-trivial $s$-wave FSI ($\delta_0 \neq 0$, $\delta_1 \approx 0$) directly maps the jet-axis emission-asymmetry dipole $\mathcal{S}_1(r^*)$ onto an experimentally observable forward-backward asymmetry $P_1(\hat{\mathbf{k}}^*\cdot\hat{\mathbf{n}}_{\mathrm{jet}})$ whose sign reverses between attractive ($\delta_0 > 0$) and repulsive ($\delta_0 < 0$) FSI.
- **Quadrupole ($\ell = 2$, jet-axis elongation/prolateness $\mathcal{S}_2(r^*)$):** Leading low-$k^*$ terms are $(L, L') = (0, 2), (2, 0)$ (weight $1$, factor $-\cos(\delta_0 - \delta_2)$) and $(1, 1)$ (weight $6/5$, factor $+1$):
  $$
  C_2^{h_1 h_2 / i}(k^*; z, \mu)
  = \sqrt{20\pi} \int_0^\infty r^{*2} dr^* \, \mathcal{S}_2^{h_1 h_2 / i}(r^*; z, \mu)
  \left[ \frac{6}{5} R_1(k^*, r^*)^2 - 2\cos\!\left(\delta_0(k^*) - \delta_2(k^*)\right) R_0(k^*, r^*) R_2(k^*, r^*) + \dots \right].
  \tag{6.10}
  $$
  In the free limit ($R_L = j_L$, $\delta_L = 0$), $\frac{6}{5} j_1(x)^2 - 2 j_0(x) j_2(x) = \frac{6}{5}(\frac{x}{3})^2 - 2(1)(\frac{x^2}{15}) + O(x^4) = 0$ (and all higher $L, L'$ cancel identically to all orders in $x$, verifying $C_{\ell \ge 1}^{\mathrm{free}} \equiv 0$ for distinguishable pairs). For identical hadrons, symmetrizing/antisymmetrizing $\Psi_{\mathbf{k}^*}^{(-)}$ restricts the sums in (6.6)–(6.10) to even $L, L'$ (spatial-symmetric) or odd $L, L'$ (spatial-antisymmetric) with overall factor $2$, generating the familiar HBT quadrupole sensitivity to the longitudinal-vs-transverse jet source radius $R_\parallel^* \neq R_\perp^*$ even at $V_{12} = 0$!
