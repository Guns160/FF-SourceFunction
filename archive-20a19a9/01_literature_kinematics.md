# 01. Literature Audit, Exact Kinematics, Boost Mapping, and Baseline Normalization

This document establishes the rigorous literature conventions, exact relativistic kinematics, Lorentz-boost spacetime mapping, leading-twist $e^+e^- \to h_1 h_2 X$ phase-space factorization, free-particle ($V_{12} \to 0$) quantum-statistics limit, and exact normalization factor $\mathcal{N}$ (Resolution Criterion 4 & Barrier 4) for the operator-level factorization between femtoscopic hadron-hadron source functions and QCD extended dihadron fragmentation functions (extDiFFs). Every algebraic, Jacobian, boost, phase-space, and spin-averaging identity below is independently verified symbolically and numerically in [`verify_kinematics.py`](file:///home/antigravity/femto_diff_proof/verify_kinematics.py).

---

## 1. Literature Audit & Convention Reconciliation

### 1.1 Conventions in Key References

1. **Pitonyak, Cocuzza, Metz, Prokudin, and Sato, PRL 132 (2024) 011902 [`arXiv:2305.11995`], and Comment [`arXiv:2502.15817`]:**
   - **Light-cone convention:** The fragmenting parton moves along the **minus** light-cone direction ($P_h^-$ large, $z_a = P_a^-/k^-$, $\xi^- = 0$, Fourier transform $\int \frac{d\xi^+ d^2\boldsymbol{\xi}_\perp}{(2\pi)^3} e^{i k \cdot \xi}$, Dirac projection $\gamma^-$).
   - **Color averaging:** In Eq. (1) of `arXiv:2305.11995`, the color-averaging factor $1/N_i$ ($N_q = N_c = 3$, $N_g = N_c^2 - 1 = 8$) is included **inside** the definition of $\Delta_{\alpha\beta}^{h_1 h_2/i}$.
   - **Fundamental $n$-hadron number-density prefactor:** To satisfy the $n$-hadron number sum rule $\int d\mathrm{PS}_n\, D_1^{\{h_a\}_n/i} = \langle \prod_{k=0}^{n-1}(N-k)\rangle$ and the unintegrated momentum sum rule $\sum_{h_1} \int_0^{1-z_2} dz_1 \int d^2\mathbf{P}_{1\perp}\, z_1 D_1^{h_1 h_2/i}(z_1, z_2, \mathbf{P}_{1\perp}, \mathbf{P}_{2\perp}) = (1-z_2) D_1^{h_2/i}(z_2, \mathbf{P}_{2\perp})$, the $n=2$ parton-frame uDiFFs are defined with:
     $$D_1^{h_1 h_2/q}(z_1, z_2, \mathbf{P}_{1\perp}, \mathbf{P}_{2\perp}) = \frac{1}{64\pi^3 z_1 z_2} \mathrm{Tr}\!\left[\Delta^{h_1 h_2/q}_{\text{Pit}}\gamma^-\right], \qquad D_1^{h_1 h_2/g}(z_1, z_2, \mathbf{P}_{1\perp}, \mathbf{P}_{2\perp}) = \frac{z}{32\pi^3 z_1 z_2 P_h^-} \delta_\perp^{\alpha\beta}\Delta_{\text{Pit},\alpha\beta}^{h_1 h_2/g}.$$
   - **Variable-transformation rule:** Transforming from $(z_1, z_2, \mathbf{P}_{1\perp}, \mathbf{P}_{2\perp})$ to $(z, \zeta, \mathbf{k}_T, \mathbf{R}_T)$ introduces Jacobian $J = z^3/2$; using $z_1 z_2 = z^2(1-\zeta^2)/4$ and integrating over $\mathbf{k}_T$ yields the collinear extDiFFs (Eqs. (15), (S15)):
     $$D_1^{h_1 h_2/q}(z, \zeta, \mathbf{R}_T^2) = \frac{z}{32\pi^3(1-\zeta^2)} \int d^2\mathbf{k}_T\, \mathrm{Tr}\!\left[\Delta_{\text{Pit}}^{h_1 h_2/q}\gamma^-\right], \qquad D_1^{h_1 h_2/g}(z, \zeta, \mathbf{R}_T^2) = \frac{z^2}{16\pi^3(1-\zeta^2)P_h^-} \delta_T^{\alpha\beta}\int d^2\mathbf{k}_T\,\Delta_{\text{Pit},\alpha\beta}^{h_1 h_2/g}.$$
   - **Invariant-mass DiFF:** Changing variables from $\mathbf{R}_T$ to $(M_h, \phi_{R_T})$ gives $|\partial^2\mathbf{R}_T/\partial(M_h, \phi_{R_T})| = \frac{1}{4}(1-\zeta^2)M_h$; integrating $\phi_{R_T} \in [0, 2\pi)$ yields $D_1^{h_1 h_2/i}(z, M_h) = \frac{\pi}{2} M_h \int d\zeta\, (1-\zeta^2) D_1^{h_1 h_2/i}(z, \zeta, \mathbf{R}_T^2)$, with operator prefactor $\frac{z M_h}{64\pi^2 N_c}$ (Eq. (4c) of `arXiv:2502.15817`).
   - **LO evolution:** At $\mathcal{O}(\alpha_s)$, the inhomogeneous diagram ($i \to j+k$ with separate single-hadron fragmentations) is UV-finite at fixed $\mathbf{R}_T$ (or $M_h$), so $D_1^{h_1 h_2/i}(z, \zeta, \mathbf{R}_T^2; \mu)$ and $D_1^{h_1 h_2/i}(z, M_h; \mu)$ satisfy the **homogeneous** timelike DGLAP equation with convolution measure $dw/w$ (Eq. (21) of `arXiv:2305.11995`), whereas $D_1^{h_1 h_2/i}(z_1, z_2, \mathbf{R}_T; \mu)$ obeys the same homogeneous evolution with measure $dw/w^2$ (Eq. (15b) of `arXiv:2502.15817`).
   - **Reconciliation with Rogers, Radici, Courtoy, and Rainaldi, PRD 111 (2025) 056001 [`arXiv:2412.12282`] & Reply, PRD 113 (2026) 038902 [`arXiv:2602.09211`]:** Rogers et al. use the **plus** light-cone direction ($P_h^+$ large, $\gamma^+$, $\xi^+ = 0$) and define a universal unintegrated fragmentation correlator $d(\xi, -\xi\mathbf{k}_T, \{P_h\}) = \frac{1}{4\xi}\Delta_{\text{Pit}}$ with a prefactor independent of hadron number $n$, keeping all $n$-body Lorentz-invariant phase-space factors $\prod_{a=1}^n \frac{d^3\mathbf{P}_a}{(2\pi)^3 2E_a}$ outside the FF. Crucially, both groups obtain the **exact same** operator definition for $D_1^{h_1 h_2/i}(z, M_h)$, $D_1^{h_1 h_2/i}(z, \zeta, \mathbf{R}_T)$, and hence $\widetilde{D}_1^{h_1 h_2/i}(z, \mathbf{k}^*)$, as well as the **exact same** collinear factorization formula for $e^+e^- \to h_1 h_2 X$ and the **exact same** homogeneous $dw/w$ timelike DGLAP evolution.

2. **Kang, Metz, Pitonyak, and Zhang, PRL 136 (2026) 081905 [`arXiv:2507.17444`]:**
   - Uses the Pitonyak et al. minus-light-cone convention, working with the $(z_1, z_2, \mathbf{R}_T)$ extDiFF (denoted $\xi_1, \xi_2, \mathbf{R}_T$ with $\xi = \xi_1 + \xi_2$):
     $$D_1^{h_1 h_2/q}(\xi_1, \xi_2, \mathbf{R}_T) = \frac{\xi^2}{64\pi^3 \xi_1 \xi_2} \int d^2\mathbf{k}_T\, \mathrm{Tr}\!\left[\Delta_{\text{Pit}}^{h_1 h_2/q}\gamma^-\right] = \frac{2}{\xi} D_1^{h_1 h_2/q}(\xi, \zeta, \mathbf{R}_T).$$
   - Because $D_1(\xi_1, \xi_2, \mathbf{R}_T)$ is a density in $(\xi_1, \xi_2, \mathbf{R}_T)$, both its $e^+e^-$ cross section (Eq. (S1)) and its homogeneous timelike DGLAP equation (Eq. (S3)) carry convolution measure $dw/w^2$.
   - Explicitly evaluates the perturbative large-$|\mathbf{R}_T| \gg \Lambda_{\mathrm{QCD}}$ OPE/matching of $D_1^{h_1 h_2/q}(\xi_1, \xi_2, \mathbf{R}_T)$ onto two single-hadron FFs (Eq. (5)):
     $$D_1^{h_1 h_2/q}(\xi_1, \xi_2, \mathbf{R}_T)\Big|_{R_T \gg \Lambda_{\mathrm{QCD}}} = \frac{1}{\mathbf{R}_T^2} \frac{C_F \alpha_s}{2\pi^2} \int_{\xi_1}^{1-\xi_2} \frac{dw}{w(1-w)} \frac{1+w^2}{1-w} D_1^{h_1/q}\!\left(\frac{\xi_1}{w}\right) D_1^{h_2/g}\!\left(\frac{\xi_2}{1-w}\right) + (h_1 \leftrightarrow h_2),$$
     which bridges the free-hadron DiFF regime to the $\mathcal{O}(\alpha_s)$ perturbative EEC jet function $dJ_q/dz_\chi = \frac{\alpha_s}{4\pi}\frac{3C_F}{z_\chi}$ (Eq. (6)) and exhibits the $1/\mathbf{R}_T^2$ short-distance tail responsible for the inhomogeneous UV divergence upon $\mathbf{R}_T$-integration.

3. **Bianconi, Boffi, Jakob, and Radici (BBJR), PRD 62 (2000) 034008 [`hep-ph/9907475`]:**
   - Pioneer field-theoretic formulation of the dihadron correlator $\Delta_{ij}(k; P_1, P_2)$ (Eq. (9)), working in the minus-light-cone DHF ($P_h^-$ large, $\mathbf{P}_{hT}=0$) with variables $z_h = z_1+z_2$, $\xi_{\text{BBJR}} = z_1/z_h = (1+\zeta)/2$, and $R = (P_1-P_2)/2$.
   - **Prefactor discrepancy:** BBJR Eq. (11) defines $\Delta[\Gamma] = \frac{1}{4 z_h}\int dk^+ \mathrm{Tr}[\Delta \Gamma]\big|_{\zeta^-=0}$ (without the $1/(16\pi^3 z_1 z_2)$ two-body phase-space factor and with $1/(4z_h)$ copied from single-hadron fragmentation). As shown by Pitonyak et al. (2024), this legacy prefactor does not yield a number density in $(z_h, \xi_{\text{BBJR}}, \mathbf{k}_T, \mathbf{R}_T)$ and alters the $z$-weighting of evolution kernels by a factor of $z$.

4. **Ceccopieri, Radici, and Bacchetta, PLB 650 (2007) 81 [`hep-ph/0703265`]:**
   - Uses jet calculus to derive the LO evolution of $M_h$-integrated collinear DiFFs $D_1^{i\to h_1 h_2}(z_1, z_2, Q^2)$ (Eq. (3)/(14), containing both the homogeneous $du/u^2$ term and the inhomogeneous $\hat{P}_{lk}^i(u) D_1^{k\to h_1}(z_1/u) D_1^{l\to h_2}(z_2/(1-u))$ term) and of fixed-$R_T^2$ extDiFFs $D_1^{i\to h_1 h_2}(z_1, z_2, R_T^2, Q^2)$ (Eq. (24)):
     $$\frac{d}{d\ln Q^2} D_1^{i\to h_1 h_2}(z_1, z_2, R_T^2, Q^2) = \frac{\alpha_s(Q^2)}{2\pi} \int_{z_1+z_2}^1 \frac{du}{u^2} D_1^{j\to h_1 h_2}\!\left(\frac{z_1}{u}, \frac{z_2}{u}, R_T^2, Q^2\right) P_{ji}(u).$$
   - Demonstrates that fixing $R_T^2$ (or $M_h^2$) breaks the collinear degeneracy between $1\to 2$ partonic branching at scale $k_i^2 \sim R_T^2$ and direct fragmentation, rendering the LO extDiFF evolution strictly homogeneous, while integrating over $R_T^2$ up to $Q^2$ restores the inhomogeneous term via $\frac{d}{d\ln Q^2}\int^{Q^2} \frac{dR_T^2}{R_T^2} \frac{\alpha_s(R_T^2)}{2\pi}\hat{P} \otimes D_1 D_1$.

5. **Anchishkin, Heinz, and Renk, PRC 57 (1998) 1428 [`nucl-th/9710051`]:**
   - Defines $C(q, K) = P_2(p_a, p_b)/[P_1(p_a) P_1(p_b)]$ with $P_2 = E_a E_b \frac{d^6 N}{d^3p_a d^3p_b}$, $P_1 = E \frac{d^3 N}{d^3p}$, and equal-mass convention $q = p_a - p_b = 2k^*$, $K = (p_a + p_b)/2$.
   - Derives the exact non-relativistic two-particle emission formula incorporating asynchronous emission times ($t_a \neq t_b$) and free propagation of the earlier-emitted particle between $t_a$ and $t_b$, proving that free propagation during $\Delta t$ is essential to recover the exact free-particle HBT limit $C(q, K) = 1 \pm \frac{|\int d^4x\, e^{iq\cdot x} S(x, K)|^2}{\int d^4x\, S(x, K+q/2)\int d^4y\, S(y, K-q/2)}$ (Eq. (1)/(54)), and derives the Koonin-Pratt formula $P_2(p_a, p_b) \approx \int d^3y\, |\Phi_{q/2}(\mathbf{y})|^2 \int dy^0 D(y, K)$ in the PRF under the smoothness and equal-time approximations (Eq. (65)).

6. **Smith and Blum, PRC 114 (2026) 014908 [`arXiv:2602.02810`]:**
   - Uses unequal-mass covariant decomposition $p_1^\mu = (1+\alpha)P^\mu + q^\mu$, $p_2^\mu = (1-\alpha)P^\mu - q^\mu$ with $P^\mu = (p_1^\mu + p_2^\mu)/2$, $\alpha = (m_1^2 - m_2^2)/(4P^2)$, and PRF $q^{*\mu} = (0, \mathbf{q}^*)$ (their $\mathbf{q}^*$ equals our $\mathbf{k}^*$!).
   - Establishes the systematic smoothness expansion $S(\mathbf{r}^*, \mathbf{k}^*) = S(\mathbf{r}^*) + k_i^* S_i(\mathbf{r}^*) + k_i^* k_j^* S_{ij}(\mathbf{r}^*) + \dots$ and on-shell expansion around $P^\mu \approx p^\mu$:
     - For angle-dependent $C(\mathbf{k}^*)$, corrections begin at $\mathcal{O}(|\mathbf{k}^*|)$ in general (with $\varepsilon_i = 0$ for identical particles by exchange symmetry, leaving $K_i S_i$ only);
     - For angle-averaged $C(k^*)$, all odd-order smoothness kernels vanish for real central potentials, so corrections start strictly at $\mathcal{O}(\mathbf{k}^{*2})$ (Eq. (43));
     - Verifies exact free-particle limits: distinguishable $C(\mathbf{k}^*) \equiv 1$ to all orders, identical spin-$s$ particles $C_{\text{smooth}}(\mathbf{k}^*) = 1 + \frac{(-1)^{2s}}{2s+1} \int d^3\mathbf{r}^* \cos(2\mathbf{k}^*\cdot\mathbf{r}^*) S(\mathbf{r}^*)$ (Eqs. (51)-(52));
     - Note on the equal-time approximation (ETA): while Smith & Blum's Sec. VI heuristic estimate $\mathcal{O}(k^{*2}\Delta t^*/M)$ reflects only the free-particle / CM-energy phase, for **interacting pairs** ($V_{12}\neq 0$) the exact 4D Bethe-Salpeter / NR-QFT scattered wave obeys $\Phi_{\mathbf{0}}^{(-)*}(\Delta t^*, r^*) = 1 + (f_0/r^*)\mathrm{erf}\!\left(r^*/\sqrt{2i|\Delta t^*|/M_a}\right)$ (matching Bellini, Blum, Kalweit & Puccio, PRC 103, 014907 (2021) and verified in `04_adversarial_audit.md`), which yields a **non-vanishing $\mathbf{k}^*\to\mathbf{0}$** ETA correction controlled by the dimensionless Fresnel/diffusion parameter $\xi_{\text{ET}} = \tau_{\text{src}}/(M_a R_{\text{src}}^2)$ rather than vanishing as $k^{*2}$.

7. **Xiong, Yuan, Liu, Yu, Liu, and Geng, Chin. Phys. C (2026) [`arXiv:2512.06904`]:**
   - Uses the standard Koonin-Pratt formula $C(k) = \int d^3\mathbf{r}\, S_{12}(\mathbf{r}) |\Psi^{(-)}(\mathbf{r}, \mathbf{k})|^2$ with normalized Gaussian benchmark $S_{12}(\mathbf{r}) = (2\sqrt{\pi} R)^{-3} e^{-r^2/(4R^2)}$ (so $\langle r^2 \rangle = 6 R^2$, matching $R_{\text{eff}}^2 = \frac{1}{6}\int d^3\mathbf{r}\, r^2 S_{12}(\mathbf{r}) = R^2$) and incoming spherical wave asymptotics $\psi_0(r, k) \to \frac{1}{2ikr}(e^{ikr} - e^{-2i\delta} e^{-ikr})$.
   - Proves mathematically that extracting $S_{12}$ from $C(k)$ is a severely ill-posed Fredholm integral equation of the first kind (singular values of $K_{mn}$ decay across $>15$ orders of magnitude), directly underscoring why RG evolution of $F_i(\mathbf{r}^*; z, \mu)$ in Theorem 2 must be established at the operator level rather than solely by inverting the Koonin-Pratt integral operator $\mathcal{K}$.

### 1.2 Convention Alignment Table & Flagged Discrepancies

| Convention Item | Our Setup (Project Standard) | Pitonyak et al. (PRL 2024) | Kang et al. (PRL 2026) | BBJR (PRD 2000) | Alignment / Flag |
| :--- | :--- | :--- | :--- | :--- | :--- |
| Large LC component | $P_h^+ \sim Q/\sqrt{2}$, $\xi^+ = 0$, $\gamma^+$ | $P_h^-$, $\xi^- = 0$, $\gamma^-$ | $P_h^-$, $x^- = 0$, $\gamma^-$ | $P_h^-$, $\zeta^- = 0$, $\gamma^-$ | Exact spatial reflection $z \leftrightarrow -z$ ($+ \leftrightarrow -$). |
| Color factor $1/N_i$ | Outside $\Delta$ (explicit in $D_1$) | Inside $\Delta$ (Eq. (1)) | Suppressed in Eq. (1) ("color average understood") | Outside / absorbed | **Combined prefactor $\frac{z}{32\pi^3(1-\zeta^2)N_c}$ matches Pitonyak Eq. (15) identically.** |
| Quark extDiFF vars | $D_1(z, \zeta, \mathbf{R}_T)$ | $D_1(z, \zeta, \mathbf{R}_T^2)$ | $D_1(\xi_1, \xi_2, \mathbf{R}_T)$ | $D_1(z_h, \xi, \mathbf{R}_T^2)$ | **Factor of $z/2$:** $D_1(z, \zeta, \mathbf{R}_T) = \frac{z}{2} D_1(z_1, z_2, \mathbf{R}_T)$. BBJR's $1/(4z_h)$ lacks $1/(16\pi^3 z_1 z_2)$ and is NOT a number density. |
| Gluon extDiFF pref. | $\frac{z^2}{16\pi^3(1-\zeta^2)P_h^+(N_c^2-1)}$ | $\frac{z^2}{16\pi^3(1-\zeta^2)P_h^-(N_c^2-1)}$ | Same (by ref. [49]) | N/A | **Exact match** under $+\leftrightarrow -$. |
| DGLAP measure | $\int_z^1 \frac{du}{u} P_{ji}^{(T)}(z/u)$ for $D_1(z,\zeta,\mathbf{R}_T)$ and $\widetilde{D}_1(z,\mathbf{k}^*)$ | $\int_z^1 \frac{dw}{w} P_{i\to i'}(w)$ for $D_1(z,\zeta,\mathbf{R}_T^2)$ | $\int_\xi^1 \frac{dw}{w^2} \hat{P}_T(w)$ for $D_1(\xi_1,\xi_2,\mathbf{R}_T)$ | Not derived | **Crucial:** $\zeta(\mathbf{k}^*)$ and $\mathbf{R}_T(\mathbf{k}^*)$ are $z$-independent, so $\widetilde{D}_1(z, \mathbf{k}^*)$ evolves with **$du/u$** (NOT $du/u^2$!). |
| Wilson line $\mathcal{W}_n$ | $\mathcal{W}_n(\xi,\infty) = \mathcal{P}\exp[-ig_s\int_0^\infty ds\, n\cdot A(\xi+sn)]$ | $W(\infty, \xi)$ with $W(0,\infty)$ on right | Suppressed | Light-cone gauge | **Flagged notation:** With $D_\mu = \partial_\mu + ig_s A_\mu$, path ordering $\mathcal{P}$ places larger $s$ to the left so $\mathcal{W}_n(\xi,\infty) \to U(\infty)\mathcal{W}_n(\xi,\infty)U^\dagger(\xi)$ (same object Pitonyak writes as $W(\infty,\xi)$). Its conjugate is $\mathcal{W}_n^\dagger(0,\infty) = \overline{\mathcal{P}}\exp[+ig_s\int_0^\infty ds\, n\cdot A(sn)] \to U(0)\mathcal{W}_n^\dagger(0,\infty)U^\dagger(\infty)$, closing the color trace at $\infty^-$. |
| Correlator phase & frame | $e^{i k^+\xi^- - i\mathbf{k}_T\cdot\boldsymbol{\xi}_T}$ in DHF, arguments written $(z_1,z_2,\mathbf{P}_{1\perp},\mathbf{P}_{2\perp})$ | $e^{ik\cdot\xi} = e^{ik^-\xi^+}$ in parton frame ($\mathbf{k}_\perp=0$) | $e^{ik\cdot x}$ | $e^{ik\cdot\zeta}$ | **Verified equivalent:** Null rotation DHF $\leftrightarrow$ parton frame has unit Jacobian on $\xi^+=0$ and preserves $k\cdot\xi$ (Section 2.4). |

**Verdict on Prefactors:** There is **no factor-of-2, sign, or $\pi$ error** in the problem setup's formulas for $M_h^2$, $k_z^*$, $|\partial(\zeta,\mathbf{R}_T)/\partial^3\mathbf{k}^*|$, $D_1^{h_1 h_2/q}(z,\zeta,\mathbf{R}_T;\mu)$, or $\widetilde{D}_1^{h_1 h_2/i}(z,\mathbf{k}^*;\mu)$ relative to Pitonyak et al. PRL 132 (2024) 011902. The only convention differences to keep strictly aligned across all swarm sections are: (i) the $+\leftrightarrow -$ light-cone orientation, (ii) color factor $1/N_c$ outside $\Delta$, (iii) Wilson-line path-ordering convention ($\infty$ on the left of $\mathcal{W}_n(\xi,\infty)\psi(\xi)$), and (iv) the $du/u$ DGLAP measure for $(z, \mathbf{k}^*)$ vs $du/u^2$ for $(z_1, z_2, \mathbf{R}_T)$.

---

## 2. Exact Kinematic Verification & Lorentz-Boost Geometry

### 2.1 Dihadron Frame (DHF) Parametrization and Invariant Mass Identity

In Minkowski spacetime with $g^{\mu\nu} = \mathrm{diag}(+,-,-,-)$ and light-cone components $v^\pm = (v^0 \pm v^3)/\sqrt{2}$, $a\cdot b = a^+ b^- + a^- b^+ - \mathbf{a}_T \cdot \mathbf{b}_T$. In the DHF, $\mathbf{P}_{hT} = \mathbf{P}_{1T} + \mathbf{P}_{2T} = \mathbf{0}_T$, $P_h^+ > 0$, $\mathbf{P}_{1T} = -\mathbf{P}_{2T} = \mathbf{R}_T$, and with $z = z_1 + z_2$, $\zeta = (z_1 - z_2)/z \in (-1, 1)$:
$$P_1^+ = \frac{1+\zeta}{2} P_h^+, \qquad P_2^+ = \frac{1-\zeta}{2} P_h^+.$$
Imposing the on-shell conditions $P_a^2 = 2 P_a^+ P_a^- - \mathbf{P}_{aT}^2 = M_a^2$ ($a=1,2$) fixes the minus components uniquely:
$$P_1^\mu = \left(\frac{1+\zeta}{2}P_h^+,\; \frac{M_1^2 + \mathbf{R}_T^2}{(1+\zeta)P_h^+},\; \mathbf{R}_T\right)_{\!\text{LC}}, \qquad P_2^\mu = \left(\frac{1-\zeta}{2}P_h^+,\; \frac{M_2^2 + \mathbf{R}_T^2}{(1-\zeta)P_h^+},\; -\mathbf{R}_T\right)_{\!\text{LC}}.$$
Summing gives $P_h^\mu = P_1^\mu + P_2^\mu = \left(P_h^+,\; P_1^- + P_2^-,\; \mathbf{0}_T\right)_{\text{LC}}$, so the squared invariant mass $M_h^2 = P_h^2 = 2 P_h^+ P_h^-$ is:
$$M_h^2 = 2 P_h^+ \left(\frac{M_1^2 + \mathbf{R}_T^2}{(1+\zeta)P_h^+} + \frac{M_2^2 + \mathbf{R}_T^2}{(1-\zeta)P_h^+}\right) = \frac{2 M_1^2}{1+\zeta} + \frac{2 M_2^2}{1-\zeta} + \frac{4\mathbf{R}_T^2}{1-\zeta^2}. \tag{2.1}$$
Inverting Eq. (2.1) for $\mathbf{R}_T^2 \ge 0$ gives:
$$\mathbf{R}_T^2 = \frac{1-\zeta^2}{4} M_h^2 - \frac{1-\zeta}{2} M_1^2 - \frac{1+\zeta}{2} M_2^2, \tag{2.2}$$
which requires $M_h \ge M_1 + M_2$ and restricts $\zeta$ at fixed $M_h$ to the physical interval
$$\zeta_{\min/\max}(M_h) = \frac{M_1^2 - M_2^2}{M_h^2} \mp \frac{\lambda^{1/2}(M_h^2, M_1^2, M_2^2)}{M_h^2}, \qquad \lambda(a,b,c) \equiv a^2 + b^2 + c^2 - 2ab - 2ac - 2bc.$$

### 2.2 Exact Lorentz Boost Matrix $\Lambda_{\text{DHF}\to\text{PRF}}$

In the DHF, $P_h^+ > 0$, $P_h^- = M_h^2/(2P_h^+)$, $\mathbf{P}_{hT} = \mathbf{0}_T$, so:
$$P_h^0 = \frac{P_h^+ + P_h^-}{\sqrt{2}} = M_h \cosh y_h, \qquad P_h^3 = \frac{P_h^+ - P_h^-}{\sqrt{2}} = M_h \sinh y_h,$$
with exact pair rapidity along the $+z$-axis:
$$y_h = \frac{1}{2}\ln\!\left(\frac{P_h^+}{P_h^-}\right) = \ln\!\left(\frac{\sqrt{2} P_h^+}{M_h}\right), \qquad e^{y_h} = \frac{\sqrt{2}P_h^+}{M_h}, \qquad e^{-y_h} = \frac{M_h}{\sqrt{2}P_h^+}. \tag{2.3}$$
The pure longitudinal boost $\Lambda_{\text{DHF}\to\text{PRF}}$ mapping contravariant 4-vectors $v^\mu_{\text{DHF}} \mapsto v^{*\mu} = (\Lambda_{\text{DHF}\to\text{PRF}})^\mu{}_\nu v^\nu_{\text{DHF}}$ to the Pair Rest Frame (PRF) has:
- **Cartesian representation** on $(v^0, v^1, v^2, v^3)^T$ (with $\gamma_h = \cosh y_h = P_h^0/M_h$, $\beta_h = \tanh y_h = P_h^3/P_h^0$):
  $$\Lambda_{\text{DHF}\to\text{PRF}}^{(\text{Cart})} = \begin{pmatrix} \cosh y_h & 0 & 0 & -\sinh y_h \\ 0 & 1 & 0 & 0 \\ 0 & 0 & 1 & 0 \\ -\sinh y_h & 0 & 0 & \cosh y_h \end{pmatrix} = \begin{pmatrix} \gamma_h & 0 & 0 & -\gamma_h \beta_h \\ 0 & 1 & 0 & 0 \\ 0 & 0 & 1 & 0 \\ -\gamma_h \beta_h & 0 & 0 & \gamma_h \end{pmatrix}, \tag{2.4}$$
  satisfying $\Lambda^T g \Lambda = g$, $\det\Lambda = +1$, and $\Lambda P_h = (M_h, 0, 0, 0)^T$.
- **Light-cone representation** on $(v^+, v^-, v^1, v^2)^T$ (strictly diagonal):
  $$\Lambda_{\text{DHF}\to\text{PRF}}^{(\text{LC})} = \mathrm{diag}\!\left(e^{-y_h},\; e^{+y_h},\; 1,\; 1\right) = \mathrm{diag}\!\left(\frac{M_h}{\sqrt{2}P_h^+},\; \frac{\sqrt{2}P_h^+}{M_h},\; 1,\; 1\right). \tag{2.5}$$
- **Action on the Wilson-line direction $n^\mu = (0, 1, \mathbf{0}_T)_{\text{LC}}$:**
  $$n^{*\mu} = \left(0,\; e^{+y_h},\; \mathbf{0}_T\right)_{\text{LC}} = \frac{e^{y_h}}{\sqrt{2}}(1, 0, 0, -1)_{\text{Cart}}. \tag{2.6}$$
  Since $\mathcal{W}_n(\xi, \infty)$ is invariant under rescaling $n^\mu \to \lambda n^\mu$ ($\lambda > 0$), in the PRF the gauge link runs along the unit anti-jet lightlike ray $\hat{n}^{*\mu} = \frac{1}{\sqrt{2}}(1, 0, 0, -1)$ (opposite to $\hat{\mathbf{n}}_{\text{jet}} = +\hat{\mathbf{z}}$). This explicitly breaks PRF $SO(3)$ symmetry down to axial $SO(2)$ symmetry about $\hat{\mathbf{n}}_{\text{jet}}$, governing the spherical harmonic multipole structure $Y_{\ell 0}(\hat{\mathbf{r}}^*\cdot\hat{\mathbf{n}}_{\text{jet}})$ of the QCD source kernel $\mathcal{S}_{12}^{h_1 h_2/i}(\mathbf{r}^*; z, \mu)$.

### 2.3 Exact Momentum Mapping $(\zeta, \mathbf{R}_T) \leftrightarrow \mathbf{k}^*$ and Jacobian

Applying Eq. (2.5) to $P_1^\mu$ and $P_2^\mu$:
1. **Transverse components:** $\mathbf{k}_T^* = \mathbf{P}_{1T}^* = \mathbf{P}_{1T} = \mathbf{R}_T$ (and $\mathbf{P}_{2T}^* = -\mathbf{R}_T = -\mathbf{k}_T^*$).
2. **Longitudinal component $k_z^*$:** Since $P_1^{*+} = e^{-y_h} P_1^+ = \frac{1+\zeta}{2}\frac{M_h}{\sqrt{2}}$ and simultaneously $P_1^{*+} = \frac{E_1^* + k_z^*}{\sqrt{2}}$ with $E_{1,2}^* = \sqrt{M_{1,2}^2 + \mathbf{k}^{*2}}$ and $M_h = E_1^* + E_2^*$:
   $$\frac{1+\zeta}{2} M_h = E_1^* + k_z^* \implies k_z^* = \frac{1+\zeta}{2} M_h - E_1^*. \tag{2.7}$$
   Using $E_1^{*2} - E_2^{*2} = M_1^2 - M_2^2$ and $E_1^* + E_2^* = M_h$, we have $E_1^* - E_2^* = \frac{M_1^2 - M_2^2}{M_h}$, hence $E_1^* = \frac{M_h}{2} + \frac{M_1^2 - M_2^2}{2M_h}$ and $E_2^* = \frac{M_h}{2} - \frac{M_1^2 - M_2^2}{2M_h}$. Substituting $E_1^*$ into Eq. (2.7) yields the second form:
   $$k_z^* = \frac{\zeta}{2} M_h - \frac{M_1^2 - M_2^2}{2 M_h}. \tag{2.8}$$
   Inverting for $\zeta(\mathbf{k}^*)$ gives:
   $$\zeta(\mathbf{k}^*) = \frac{2 k_z^* + E_1^* - E_2^*}{E_1^* + E_2^*} = \frac{2 k_z^*}{M_h} + \frac{M_1^2 - M_2^2}{M_h^2}, \tag{2.9}$$
   with threshold value at $\mathbf{k}^* = \mathbf{0}$:
   $$\zeta_0 \equiv \zeta(\mathbf{0}) = \frac{M_1 - M_2}{M_1 + M_2}, \qquad 1 + \zeta_0 = \frac{2 M_1}{M_1 + M_2}, \qquad 1 - \zeta_0 = \frac{2 M_2}{M_1 + M_2}, \qquad 1 - \zeta_0^2 = \frac{4 M_1 M_2}{(M_1+M_2)^2}. \tag{2.10}$$
3. **Exact $3\times 3$ Jacobian $\left|\frac{\partial(\zeta, \mathbf{R}_T)}{\partial^3\mathbf{k}^*}\right|$:**
   Since $\mathbf{R}_T = \mathbf{k}_T^*$ is independent of $k_z^*$, the Jacobian matrix is block-triangular, and its determinant reduces to $\left(\frac{\partial\zeta}{\partial k_z^*}\right)_{\mathbf{k}_T^*}$. Differentiating $1 + \zeta = \frac{2(E_1^* + k_z^*)}{E_1^* + E_2^*}$ using $\partial_{k_z^*} E_{1,2}^* = k_z^*/E_{1,2}^*$:
   $$\frac{\partial\zeta}{\partial k_z^*} = 2\,\frac{\left(1 + \frac{k_z^*}{E_1^*}\right)(E_1^* + E_2^*) - (E_1^* + k_z^*)\left(\frac{k_z^*}{E_1^*} + \frac{k_z^*}{E_2^*}\right)}{(E_1^* + E_2^*)^2} = \frac{2 (E_1^* + k_z^*)(E_2^* - k_z^*)}{E_1^* E_2^* (E_1^* + E_2^*)}.$$
   Substituting $E_1^* + k_z^* = \frac{1+\zeta}{2} M_h$, $E_2^* - k_z^* = \frac{1-\zeta}{2} M_h$, and $E_1^* + E_2^* = M_h$ yields the exact positive Jacobian:
   $$\left|\frac{\partial(\zeta, \mathbf{R}_T)}{\partial^3\mathbf{k}^*}\right| = \frac{\partial\zeta}{\partial k_z^*} = \frac{(1-\zeta^2) M_h}{2 E_1^* E_2^*} > 0. \tag{2.11}$$

### 2.4 Operator Prefactor Verification & $(1-\zeta^2)$ Cancellation in $\widetilde{D}_1^{h_1 h_2/i}(z, \mathbf{k}^*; \mu)$

1. **Null-rotation invariance between Parton Frame ($\perp$) and DHF ($T$):**
   The transverse boost keeping $v^+$ fixed is $v_\perp^+ = v_T^+$, $\mathbf{v}_\perp = \mathbf{v}_T - (v^+/k^+)\mathbf{k}_T$, $v_\perp^- = v_T^- - (\mathbf{k}_T\cdot\mathbf{v}_T)/k^+ + \frac{\mathbf{k}_T^2}{2(k^+)^2}v^+$. For the quark-field separation $\xi^\mu$ on $\xi^+ = 0$:
   $$\xi_\perp^+ = \xi_T^+ = 0, \qquad \boldsymbol{\xi}_\perp = \boldsymbol{\xi}_T, \qquad \xi_\perp^- = \xi_T^- - \frac{\mathbf{k}_T\cdot\boldsymbol{\xi}_T}{k^+},$$
   which has unit Jacobian $\left|\frac{\partial(\xi_\perp^-, \boldsymbol{\xi}_\perp)}{\partial(\xi_T^-, \boldsymbol{\xi}_T)}\right| = 1$ and leaves the Fourier phase strictly invariant: $k_\perp^+ \xi_\perp^- = k^+ \xi_T^- - \mathbf{k}_T\cdot\boldsymbol{\xi}_T$. For the hadron momenta, $\mathbf{P}_{1\perp} = \mathbf{R}_T - z_1 \mathbf{k}_T$ and $\mathbf{P}_{2\perp} = -\mathbf{R}_T - z_2 \mathbf{k}_T$, giving the exact $6\times 6$ Jacobian:
   $$\left|\frac{\partial(z_1, z_2, \mathbf{P}_{1\perp}, \mathbf{P}_{2\perp})}{\partial(z, \zeta, \mathbf{k}_T, \mathbf{R}_T)}\right| = \left|\frac{\partial(z_1, z_2)}{\partial(z, \zeta)}\right| \left|\frac{\partial(\mathbf{P}_{1\perp}, \mathbf{P}_{2\perp})}{\partial(\mathbf{k}_T, \mathbf{R}_T)}\right| = \frac{z}{2} \cdot z^2 = \frac{z^3}{2}. \tag{2.12}$$
   Multiplying Pitonyak et al.'s fundamental number-density prefactor $\frac{1}{64\pi^3 z_1 z_2 N_c}$ (quark) and $\frac{z}{32\pi^3 z_1 z_2 P_h^+ (N_c^2-1)}$ (gluon) by $z^3/2$ and substituting $z_1 z_2 = z^2(1-\zeta^2)/4$ confirms:
   $$D_1^{h_1 h_2/q}(z, \zeta, \mathbf{R}_T; \mu) = \frac{z}{32\pi^3(1-\zeta^2)N_c} \int d^2\mathbf{k}_T\, \mathrm{Tr}\!\left[\Delta^{h_1 h_2/q}\gamma^+\right], \tag{2.13a}$$
   $$D_1^{h_1 h_2/g}(z, \zeta, \mathbf{R}_T; \mu) = \frac{z^2}{16\pi^3(1-\zeta^2)P_h^+(N_c^2-1)} \delta_T^{\alpha\beta}\int d^2\mathbf{k}_T\, \Delta_{\alpha\beta}^{h_1 h_2/g}. \tag{2.13b}$$
2. **Exact cancellation of $(1-\zeta^2)$ in the PRF density $\widetilde{D}_1^{h_1 h_2/i}(z, \mathbf{k}^*; \mu)$:**
   Multiplying Eqs. (2.13a)-(2.13b) by Eq. (2.11), the factor $(1-\zeta^2)$ **cancels identically**:
   $$\widetilde{D}_1^{h_1 h_2/q}(z, \mathbf{k}^*; \mu) = \frac{z M_h}{64\pi^3 E_1^* E_2^* N_c} \int d^2\mathbf{k}_T\, \mathrm{Tr}\!\left[\Delta^{h_1 h_2/q}\gamma^+\right], \tag{2.14a}$$
   $$\widetilde{D}_1^{h_1 h_2/g}(z, \mathbf{k}^*; \mu) = \frac{z^2 M_h}{32\pi^3 E_1^* E_2^* P_h^+(N_c^2-1)} \delta_T^{\alpha\beta}\int d^2\mathbf{k}_T\, \Delta_{\alpha\beta}^{h_1 h_2/g}. \tag{2.14b}$$
   Integrating over $\mathbf{k}_T$ collapses the transverse separation $\boldsymbol{\xi}_T \to \mathbf{0}_T$ via $\int \frac{d^2\mathbf{k}_T d^2\boldsymbol{\xi}_T}{(2\pi)^2} e^{-i\mathbf{k}_T\cdot\boldsymbol{\xi}_T} f(\boldsymbol{\xi}_T) = f(\mathbf{0}_T)$. At threshold $\mathbf{k}^* \to \mathbf{0}$, $\frac{M_h}{E_1^* E_2^*} \to \frac{M_1+M_2}{M_1 M_2} = \frac{1}{\mu_{12}}$ (inverse reduced mass), with purely quadratic relativistic corrections:
   $$\frac{E_1^* E_2^*}{M_h} = \mu_{12} \left[1 + \frac{\mathbf{k}^{*2}}{2}\left(\frac{1}{M_1^2} + \frac{1}{M_2^2} - \frac{1}{M_1 M_2}\right) + \mathcal{O}\!\left(\frac{\mathbf{k}^{*4}}{M^4}\right)\right]. \tag{2.15}$$
   By Pitonyak et al.'s number sum rule, $\widetilde{D}_1^{h_1 h_2/i}(z, \mathbf{k}^*; \mu)$ is a number density in $(z, \mathbf{k}^*)$ of mass dimension $[\widetilde{D}_1] = \mathrm{GeV}^{-3}$, satisfying $\sum_{h_1, h_2} \int_0^1 dz \int d^3\mathbf{k}^*\, \widetilde{D}_1^{h_1 h_2/i}(z, \mathbf{k}^*; \mu) = \langle N(N-1)\rangle_i$.

### 2.5 Exact Spacetime Mapping: Light-Cone Hypersurface $\xi^+ = 0$ vs. PRF Equal-Time Hypersurface $\Delta t^* = 0$

A crucial structural distinction (essential to Barrier 3) separates the **parton-field separation** $\xi^\mu$ from the **pair relative emission coordinate** $x^\mu \equiv x_1^\mu - x_2^\mu$:

1. **Parton-field separation $\xi^\mu$ (between amplitude $\psi(\xi)$ and conjugate amplitude $\bar{\psi}(0)$):**
   In the DHF collinear extDiFF (after $\int d^2\mathbf{k}_T$), $\xi^\mu_{\text{DHF}} = (0, \xi^-, \mathbf{0}_T)_{\text{LC}}$. Under $\Lambda_{\text{DHF}\to\text{PRF}}$ (Eq. (2.5)):
   $$\xi^{*+} = 0, \qquad \xi^{*-} = e^{+y_h}\xi^- = \frac{\sqrt{2}P_h^+}{M_h}\xi^-, \qquad \boldsymbol{\xi}_T^* = \mathbf{0}_T.$$
   In PRF Cartesian coordinates $(t_\xi^*, \mathbf{x}_\xi^*)$, the light-cone hypersurface $\xi^+ = 0$ is **boost-invariant** and corresponds to the null plane:
   $$\xi^+ = 0 \iff \xi^{*+} = \frac{t_\xi^* + z_\xi^*}{\sqrt{2}} = 0 \iff t_\xi^* = -z_\xi^*, \qquad z_\xi^* = -\frac{\xi^{*-}}{\sqrt{2}} = -\frac{P_h^+}{M_h}\xi^-, \tag{2.16}$$
   while the Fourier phase $k^+ \xi^-$ is boost-invariant:
   $$k^+ \xi^- = k^{*+} \xi^{*-} = \frac{M_h}{\sqrt{2} z}\xi^{*-} = -\frac{M_h}{z} z_\xi^* = +\frac{M_h}{z} t_\xi^*. \tag{2.17}$$
   Thus $\xi^\mu$ is conjugate to the **total** parton momentum $k^+ = P_h^+/z$ (shifting the center-of-mass of the entire state $|P_1, P_2; X\rangle$ relative to $\langle P_1, P_2; X|$), probing PRF light-cone separations $\xi^{*-} \sim \sqrt{2} z / M_h \sim \mathcal{O}(\Lambda_{\text{had}}^{-1})$.

2. **Pair relative emission coordinate $x^\mu \equiv x_1^\mu - x_2^\mu$ (between $h_1$ and $h_2$ within a single amplitude):**
   Under $\Lambda_{\text{DHF}\to\text{PRF}}$, $x^\mu_{\text{DHF}} = (x^+, x^-, \mathbf{x}_T)_{\text{LC}}$ maps to $x^{*\mu} = (\Delta t^*, \mathbf{r}_T^*, r_z^*)$ via:
   $$\Delta t^* = \frac{e^{-y_h} x^+ + e^{+y_h} x^-}{\sqrt{2}}, \qquad r_z^* = \frac{e^{-y_h} x^+ - e^{+y_h} x^-}{\sqrt{2}}, \qquad \mathbf{r}_T^* = \mathbf{x}_T, \tag{2.18a}$$
   and inversely:
   $$x^+ = \frac{P_h^+}{M_h}(\Delta t^* + r_z^*), \qquad x^- = \frac{M_h}{2 P_h^+}(\Delta t^* - r_z^*), \qquad \mathbf{x}_T = \mathbf{r}_T^*. \tag{2.18b}$$
   Consequently, for PRF emission scales $|\mathbf{r}^*| \sim |\Delta t^*| \sim \Lambda_{\text{had}}^{-1}$, the DHF coordinates scale as $x^+ \sim \gamma_h \Lambda_{\text{had}}^{-1} \sim Q/(M_h\Lambda_{\text{had}})$ (Lorentz-dilated formation length), $x^- \sim \Lambda_{\text{had}}^{-1}/\gamma_h \sim M_h/(Q\Lambda_{\text{had}})$ (Lorentz-contracted), and $\mathbf{x}_T = \mathbf{r}_T^* \sim \Lambda_{\text{had}}^{-1}$.

3. **Covariant Wightman-Gårding / Bethe-Salpeter decomposition and hypersurface comparison:**
   For general unequal masses $M_1 \neq M_2$, note that $R^{*0} = (E_1^* - E_2^*)/2 = (M_1^2 - M_2^2)/(2 M_h) \neq 0$. Defining the covariant Wightman-Gårding relative momentum and relativistic center-of-energy coordinate:
   $$q_{\text{BS}}^\mu \equiv \frac{E_2^*}{M_h} P_1^\mu - \frac{E_1^*}{M_h} P_2^\mu = R^\mu - \frac{M_1^2 - M_2^2}{2 M_h^2} P_h^\mu, \qquad X_{\text{CM}}^\mu \equiv \frac{E_1^*}{M_h} x_1^\mu + \frac{E_2^*}{M_h} x_2^\mu, \tag{2.19}$$
   we obtain the exact Lorentz-covariant identities:
   $$P_h \cdot q_{\text{BS}} = 0, \qquad q_{\text{BS}}^{*\mu} = (0, \mathbf{k}^*), \qquad P_1 \cdot x_1 + P_2 \cdot x_2 = P_h \cdot X_{\text{CM}} + q_{\text{BS}} \cdot x = P_h \cdot X_{\text{CM}} - \mathbf{k}^* \cdot \mathbf{r}^*. \tag{2.20}$$
   Crucially, the **PRF equal-time hypersurface** $\Delta t^* = 0$ is the covariant spacelike hyperplane:
   $$\Delta t^* = 0 \iff P_h \cdot x = 0 \iff x^- = -\frac{M_h^2}{2(P_h^+)^2} x^+ = -e^{-2 y_h} x^+, \tag{2.21}$$
   which is **distinct** from the light-cone hypersurface $x^+ = 0$ ($\Delta t^* = -r_z^*$). In the extDiFF, $\xi^+ = 0$ constrains only the parton-field separation $\xi^\mu$, while $x_1^\mu, x_2^\mu$ are integrated over all 4D spacetime in the LSZ/Bethe-Salpeter reduction; reducing the 4D relative separation $x^{*\mu} = (\Delta t^*, \mathbf{r}^*)$ to the equal-time $\Delta t^* = 0$ kernel proceeds via the Bethe-Salpeter instantaneous / NREFT matching handled in `02_operator_factorization.md`.

### 2.6 Exact Phase-Space Relation for $e^+e^- \to h_1 h_2 X$

For any two on-shell 4-momenta $P_1, P_2$, inserting $1 = \int d^4 P_h\, \delta^{(4)}(P_h - P_1 - P_2)$ and evaluating the Lorentz-invariant internal measure in the PRF gives:
$$\frac{d^3\mathbf{P}_1}{2 E_1}\frac{d^3\mathbf{P}_2}{2 E_2} = d^4 P_h \frac{d^3\mathbf{k}^*}{4 E_1^* E_2^*}\delta(M_h - E_1^* - E_2^*) = \frac{d^3\mathbf{P}_h}{E_h}\cdot \frac{M_h}{4 E_1^* E_2^*} d^3\mathbf{k}^* = \frac{dP_h^+ d^2\mathbf{P}_{h\perp}}{P_h^+}\cdot \frac{M_h}{4 E_1^* E_2^*} d^3\mathbf{k}^*, \tag{2.22}$$
equivalently $\left|\frac{\partial(\mathbf{P}_1, \mathbf{P}_2)}{\partial(\mathbf{P}_h, \mathbf{k}^*)}\right| = \frac{E_1 E_2 M_h}{E_h E_1^* E_2^*}$ (verified numerically to $10^{-8}$ for arbitrary 3D boosts in `verify_kinematics.py`).

In the $e^+e^-$ CM frame ($q^\mu = (Q, \mathbf{0})$), define $z_h \equiv \frac{2 P_h \cdot q}{Q^2} = \frac{2 E_h}{Q} = z_{h1} + z_{h2}$ with $z_{ha} \equiv \frac{2 P_a \cdot q}{Q^2} = \frac{2 E_a}{Q}$, and pair direction $\hat{\mathbf{n}}_h = (\sin\theta_h\cos\phi_h, \sin\theta_h\sin\phi_h, \cos\theta_h)$. Since $|\mathbf{P}_h| = \frac{z_h Q}{2}\sqrt{1 - \frac{4M_h^2}{z_h^2 Q^2}}$, we have:
$$\frac{d^3\mathbf{P}_h}{E_h} = |\mathbf{P}_h|\, dE_h\, d\Omega_h = \frac{z_h Q^2}{4}\sqrt{1 - \frac{4 M_h^2}{z_h^2 Q^2}}\, dz_h\, d\Omega_h, \tag{2.23}$$
yielding the **exact** kinematic relation:
$$E_1 E_2 \frac{d^6\sigma}{d^3\mathbf{P}_1 d^3\mathbf{P}_2} = \frac{4 E_1^* E_2^*}{M_h\, z_h Q^2 \sqrt{1 - 4 M_h^2/(z_h^2 Q^2)}} \frac{d^6\sigma}{dz_h\, d\Omega_h\, d^3\mathbf{k}^*}. \tag{2.24}$$
At leading twist ($\Lambda_{\mathrm{QCD}}/Q \to 0$, $M_h/(z_h Q) \ll 1$), single-jet collinear factorization for $e^+e^- \to \gamma^*/Z^* \to h_1 h_2 X$ gives:
$$\frac{d^6\sigma}{dz_h\, d\Omega_h\, d^3\mathbf{k}^*} = \sum_{i=q,\bar{q},g} \int_{z_h}^1 \frac{du}{u}\, \frac{d\hat{\sigma}_i(u, \cos\theta_h; Q, \mu)}{du\, d\Omega_h}\, \widetilde{D}_1^{h_1 h_2/i}\!\left(\frac{z_h}{u}, \mathbf{k}^*; \mu\right)\left[1 + \mathcal{O}\!\left(\frac{\Lambda_{\mathrm{QCD}}^2}{Q^2}\right)\right], \tag{2.25}$$
where for pure $\gamma^*$ exchange (with $e_q^2 \to \bar{e}_q^2(Q^2)$ plus parity-odd $\cos\theta_h$ forward-backward term for $\gamma^*/Z^*$):
$$\frac{d\hat{\sigma}_i(u, \cos\theta_h; Q, \mu)}{du\, d\Omega_h} = \sigma_{0,i}\left[\frac{3}{16\pi}(1+\cos^2\theta_h)\, C_{T,i}\!\left(u, \frac{Q}{\mu}\right) + \frac{3}{8\pi}\sin^2\theta_h\, C_{L,i}\!\left(u, \frac{Q}{\mu}\right)\right], \tag{2.26}$$
with $\sigma_{0,q} = \sigma_{0,\bar{q}} = \frac{4\pi\alpha_{\mathrm{em}}^2 N_c e_q^2}{3 Q^2}$, $\sigma_{0,g} = \sigma_0 \equiv \sum_{q=1}^{N_f} \sigma_{0,q}$ (where this standard SIA convention—matching Kang et al. `arXiv:2507.17444` Eq. (S1) and Mitov–Moch–Vogt—absorbs the factor of $2$ from gluon radiation off both the $q$ and $\bar{q}$ legs into $C_{T,g}$ and $C_{L,g}$), and LO coefficients $C_{T,q}^{(0)}(u) = C_{T,\bar{q}}^{(0)}(u) = \delta(1-u)$, $C_{L,q}^{(0)} = C_{T,g}^{(0)} = C_{L,g}^{(0)} = 0$. Integrating over $d\Omega_h$ (using $\int d\Omega_h \frac{3}{16\pi}(1+\cos^2\theta_h) = \int d\Omega_h \frac{3}{8\pi}\sin^2\theta_h = 1$) gives:
$$\frac{d^4\sigma}{dz_h\, d^3\mathbf{k}^*} = \sum_{i=q,\bar{q},g} \int_{z_h}^1 \frac{du}{u}\, \hat{\sigma}_i(u; Q, \mu)\, \widetilde{D}_1^{h_1 h_2/i}\!\left(\frac{z_h}{u}, \mathbf{k}^*; \mu\right)\left[1 + \mathcal{O}\!\left(\frac{\Lambda_{\mathrm{QCD}}^2}{Q^2}\right)\right], \quad \hat{\sigma}_i = \sigma_{0,i}(C_{T,i} + C_{L,i}). \tag{2.27}$$
Combining Eqs. (2.24) and (2.25) gives the leading-twist invariant pair spectrum:
$$E_1 E_2 \frac{d^6\sigma}{d^3\mathbf{P}_1 d^3\mathbf{P}_2} = \frac{4 E_1^* E_2^*}{M_h\, z_h Q^2} \sum_{i=q,\bar{q},g} \left[\frac{d\hat{\sigma}_i}{du\, d\Omega_h} \otimes \widetilde{D}_1^{h_1 h_2/i}(\cdot, \mathbf{k}^*; \mu)\right]\!(z_h; Q, \mu) \left[1 + \mathcal{O}\!\left(\frac{\Lambda_{\mathrm{QCD}}^2}{Q^2}\right)\right], \tag{2.28}$$
where $(f \otimes g)(z) \equiv \int_z^1 \frac{du}{u}\, f(u)\, g(z/u)$. For the single-hadron spectrum in the same normalization:
$$E_a \frac{d^3\sigma}{d^3\mathbf{P}_a} = \frac{4}{z_{ha} Q^2} \sum_{i=q,\bar{q},g} \left[\frac{d\hat{\sigma}_i}{du\, d\Omega_a} \otimes D_1^{h_a/i}(\cdot; \mu)\right]\!(z_{ha}; Q, \mu) \left[1 + \mathcal{O}\!\left(\frac{\Lambda_{\mathrm{QCD}}^2}{Q^2}\right)\right] \quad (a=1,2). \tag{2.29}$$

---

## 3. Free-Particle Limit ($V_{12} \to 0$) & Exact Normalization Factor $\mathcal{N}$ (Resolution Criterion 4)

### 3.1 Exact $V_{12} \to 0$ Limit: Distinguishable Pairs & Identical Spin-$s$ Bosons/Fermions

1. **Distinguishable pairs ($h_1 \neq h_2$):**
   For $V_{12} = 0$, $\Psi_{\mathbf{k}^*}^{(-)}(\mathbf{r}^*) = e^{i\mathbf{k}^*\cdot\mathbf{r}^*}$, hence $|\Psi_{\mathbf{k}^*}^{(-)}(\mathbf{r}^*)|^2 = 1$. Since $\int d^3\mathbf{r}^*\, S_{12}(\mathbf{r}^*; P_h) = 1$:
   $$C(\mathbf{k}^*; P_h)\Big|_{V_{12}=0}^{\text{dist.}} = \int d^3\mathbf{r}^*\, S_{12}(\mathbf{r}^*; P_h) = 1. \tag{3.1}$$

2. **Identical particles ($h_1 = h_2$, mass $M$, spin $s$):**
   Decompose the two-particle spin Hilbert space $\mathcal{H}_s \otimes \mathcal{H}_s = \bigoplus_{S=0}^{2s} \mathcal{H}_S$ into total spin $S$ with degeneracy $2S+1$ and unpolarized weight $w_S = \frac{2S+1}{(2s+1)^2}$ ($\sum_{S=0}^{2s} w_S = 1$). Under particle exchange $1 \leftrightarrow 2$, a total-spin-$S$ state transforms with spin-exchange parity $P_{\text{spin}}(S) = (-1)^{2s-S}$. By the spin-statistics theorem, total exchange parity must equal $(-1)^{2s}$ ($+1$ for integer-spin bosons, $-1$ for half-integer-spin fermions), fixing the **spatial exchange parity** universally for ALL spins $s$:
   $$P_{\text{space}}(S) = \frac{(-1)^{2s}}{P_{\text{spin}}(S)} = (-1)^S. \tag{3.2}$$
   The properly normalized free spatial wave function in spin channel $S$ is therefore:
   $$\Psi_{\mathbf{k}^*, S}^{(-)}(\mathbf{r}^*)\Big|_{V_{12}=0} = \frac{1}{\sqrt{2}}\left(e^{i\mathbf{k}^*\cdot\mathbf{r}^*} + (-1)^S e^{-i\mathbf{k}^*\cdot\mathbf{r}^*}\right) \implies \left|\Psi_{\mathbf{k}^*, S}^{(-)}(\mathbf{r}^*)\right|^2_{V_{12}=0} = 1 + (-1)^S \cos(2\mathbf{k}^*\cdot\mathbf{r}^*). \tag{3.3}$$
   For a general (possibly spin-polarized) source with spin-channel weights $w_S$, the free-particle HBT correlation function is:
   $$C(\mathbf{k}^*; P_h)\Big|_{V_{12}=0}^{\text{ident.}} = \sum_{S=0}^{2s} w_S \int d^3\mathbf{r}^*\, S_{12}(\mathbf{r}^*; P_h)\left[1 + (-1)^S \cos(2\mathbf{k}^*\cdot\mathbf{r}^*)\right] = \sum_{S=0}^{2s} w_S \left[1 + (-1)^S \widetilde{S}_{12}(2\mathbf{k}^*; P_h)\right], \tag{3.4}$$
   where $\widetilde{S}_{12}(\mathbf{q}; P_h) \equiv \int d^3\mathbf{r}^*\, e^{i\mathbf{q}\cdot\mathbf{r}^*} S_{12}(\mathbf{r}^*; P_h)$ is purely real because identical-particle exchange symmetry enforces $S_{12}(-\mathbf{r}^*; P_h) = S_{12}(\mathbf{r}^*; P_h)$ (and $\mathbf{q}^* = \mathbf{P}_1^* - \mathbf{P}_2^* = 2\mathbf{k}^*$).

   For an **unpolarized** spin ensemble ($w_S = \frac{2S+1}{(2s+1)^2}$), summing over $S$ gives the exact identity (verified symbolically in `verify_kinematics.py`):
   $$\sum_{S=0}^{2s} w_S (-1)^S = \frac{1}{(2s+1)^2}\sum_{S=0}^{2s} (-1)^S(2S+1) = (-1)^{2s}\!\left(\frac{s+1}{2s+1} - \frac{s}{2s+1}\right) = \frac{(-1)^{2s}}{2s+1}. \tag{3.5}$$
   Therefore:
   $$C(\mathbf{k}^*; P_h)\Big|_{V_{12}=0}^{\text{ident., unpol.}} = 1 + \frac{(-1)^{2s}}{2s+1}\,\widetilde{S}_{12}(2\mathbf{k}^*; P_h), \qquad C(\mathbf{0}; P_h)\Big|_{V_{12}=0} = 1 + \frac{(-1)^{2s}}{2s+1}. \tag{3.6}$$
   Explicit special cases:
   - **Spin-0 identical bosons** ($\pi^+\pi^+, \pi^-\pi^-, K^+K^+$): $s=0$, $w_0 = 1$:
     $$C(\mathbf{k}^*) = 1 + \widetilde{S}_{12}(2\mathbf{k}^*), \qquad C(\mathbf{0}) = 2.$$
   - **Spin-$1/2$ identical fermions** ($pp, nn, \Lambda\Lambda$): $s=1/2$, $w_0 = \frac{1}{4}$ (singlet, spatially symmetric), $w_1 = \frac{3}{4}$ (triplet, spatially antisymmetric):
     $$C(\mathbf{k}^*) = \frac{1}{4}\!\left[1 + \widetilde{S}_{12}(2\mathbf{k}^*)\right] + \frac{3}{4}\!\left[1 - \widetilde{S}_{12}(2\mathbf{k}^*)\right] = 1 - \frac{1}{2}\widetilde{S}_{12}(2\mathbf{k}^*), \qquad C(\mathbf{0}) = \frac{1}{2}.$$
   - **Spin-1 identical bosons** ($\rho^+\rho^+$): $s=1$, $w_0 = \frac{1}{9}, w_1 = \frac{3}{9}, w_2 = \frac{5}{9}$:
     $$C(\mathbf{k}^*) = 1 + \frac{1}{3}\widetilde{S}_{12}(2\mathbf{k}^*), \qquad C(\mathbf{0}) = \frac{4}{3}.$$
   - **Gaussian benchmark check:** For $S_{12}(\mathbf{r}^*) = (4\pi R^2)^{-3/2} e^{-\mathbf{r}^{*2}/(4R^2)}$ ($\langle r^{*2}\rangle = 6R^2$), $\widetilde{S}_{12}(2\mathbf{k}^*) = e^{-4\mathbf{k}^{*2} R^2} = e^{-\mathbf{q}^{*2} R^2}$, recovering the exact textbook HBT formula $C(\mathbf{k}^*) = 1 + \frac{(-1)^{2s}}{2s+1} e^{-4\mathbf{k}^{*2} R^2}$.

### 3.2 Exact Normalization Factor $\mathcal{N}$ & Resolution of Barrier 4 (Single-Jet Background)

Substituting the factorized pair cross section (Eq. (2.28) with Theorem 1's $\widetilde{D}_1^{h_1 h_2/i}(z, \mathbf{k}^*; \mu) = \widetilde{D}_{1,(0)}^{h_1 h_2/i}(z; \mu)[\int d^3\mathbf{r}^*\, \mathcal{S}_{12}^{h_1 h_2/i}(\mathbf{r}^*; z, \mu)|\Psi_{\mathbf{k}^*}^{(-)}(\mathbf{r}^*)|^2 + \mathcal{O}(\epsilon_{\text{femto}}^m)]$) and the single-hadron cross sections (Eq. (2.29)) into the raw event-mixed femtoscopic ratio $C_{\text{raw}}(\mathbf{k}^*; P_h) \equiv \sigma_{\text{tot}}(Q)\frac{E_1 E_2 (d^6\sigma/d^3\mathbf{P}_1 d^3\mathbf{P}_2)}{(E_1 d^3\sigma/d^3\mathbf{P}_1)(E_2 d^3\sigma/d^3\mathbf{P}_2)}$ yields:
$$C_{\text{raw}}(\mathbf{k}^*; P_h) = \sigma_{\text{tot}}(Q)\,\frac{z_{h1} z_{h2} Q^2}{4 z_h}\,\frac{E_1^* E_2^*}{M_h}\, \frac{\sum_i \left[\frac{d\hat{\sigma}_i}{du\,d\Omega_h}\otimes \widetilde{D}_{1,(0)}^{h_1 h_2/i}\right]\!(z_h)}{\left[\sum_j \left(\frac{d\hat{\sigma}_j}{du\,d\Omega_1}\otimes D_1^{h_1/j}\right)\!(z_{h1})\right]\left[\sum_k \left(\frac{d\hat{\sigma}_k}{du\,d\Omega_2}\otimes D_1^{h_2/k}\right)\!(z_{h2})\right]} \cdot \int d^3\mathbf{r}^*\, S_{12}(\mathbf{r}^*; P_h)\left|\Psi_{\mathbf{k}^*}^{(-)}(\mathbf{r}^*)\right|^2. \tag{3.7}$$

Expanding the kinematic arguments in the denominator around threshold $\mathbf{k}^* \to \mathbf{0}$ (where $\hat{\mathbf{n}}_{1,2} = \hat{\mathbf{n}}_h + \mathcal{O}(|\mathbf{k}_T^*|/(z_{h1,2} Q))$ and $z_{ha} = z_{ha}^{(0)} \pm \frac{k_z^*}{M_1+M_2} z_h + \mathcal{O}(\mathbf{k}^{*2}/M^2)$ with $z_{h1}^{(0)} = \frac{M_1}{M_1+M_2} z_h$, $z_{h2}^{(0)} = \frac{M_2}{M_1+M_2} z_h$):
$$z_{h1} z_{h2} = \frac{z_h^2}{4}(1-\zeta^2) = z_{h1}^{(0)} z_{h2}^{(0)}\left[1 - \frac{M_1 - M_2}{M_1 M_2} k_z^* + \mathcal{O}\!\left(\frac{\mathbf{k}^{*2}}{M^2}\right)\right], \tag{3.8a}$$
$$D_1^{h_1/j}(z_{h1}) D_1^{h_2/k}(z_{h2}) = D_1^{h_1/j}(z_{h1}^{(0)}) D_1^{h_2/k}(z_{h2}^{(0)})\left[1 + \frac{k_z^* z_h}{M_1+M_2}\left(\frac{\partial_{z_1} D_1^{h_1/j}}{D_1^{h_1/j}} - \frac{\partial_{z_2} D_1^{h_2/k}}{D_1^{h_2/k}}\right) + \mathcal{O}\!\left(\frac{\mathbf{k}^{*2}}{M^2}\right)\right]. \tag{3.8b}$$
**Important Kinematic Finding for the Remainder Exponent $m$:**
- For **identical pairs** ($h_1 = h_2$, $M_1 = M_2$), both linear $\mathcal{O}(k_z^*)$ terms in Eqs. (3.8a)-(3.8b) **vanish identically** (the ratio's kinematic background corrections start strictly at $\mathcal{O}(\mathbf{k}^{*2}/M^2)$).
- For **all distinguishable pairs** ($h_1 \neq h_2$), the 3D angle-dependent denominator carries a non-vanishing **linear** $\mathcal{O}(k_z^*/\Lambda_{\text{had}})$ kinematic/fragmentation slope ($m=1$ in 3D) whenever either $M_1 \neq M_2$ (from Eq. (3.8a) and Eq. (3.8b)) **or** the single-hadron fragmentation spectra differ, $D_1^{h_1/j}(z_{h1}^{(0)}) \neq D_1^{h_2/j}(z_{h2}^{(0)})$ (from Eq. (3.8b), even when $M_1 = M_2$, e.g., $\pi^+\pi^-$ in a $u$-quark jet or in $\gamma^*/Z^*$ exchange; only in pure-$\gamma^*$ flavor-summed $e^+e^-$ for exact charge-conjugate equal-mass pairs does $C$-invariance cancel the denominator's $\mathcal{O}(k_z^*)$ term while leaving individual quark-flavor channels linear in $k_z^*$). This linear $\mathcal{O}(k_z^*)$ slope **vanishes identically upon $4\pi$ angle averaging** over $\Omega_{\mathbf{k}^*}$ (restoring $m=2$, in exact agreement with Smith & Blum 2026).

Evaluating the threshold coefficient of Eq. (3.7) (using $\frac{z_{h1}^{(0)} z_{h2}^{(0)}}{z_h}\mu_{12} = \frac{z_h \mu_{12}^2}{M_1+M_2}$) defines the exact dimensionless **single-jet QCD correlation background factor** $\mathcal{B}_{\text{QCD}}(P_h; Q)$:
$$\mathcal{B}_{\text{QCD}}(P_h; Q) \equiv \sigma_{\text{tot}}(Q)\,\frac{z_h Q^2 \mu_{12}^2}{4(M_1+M_2)}\, \frac{\sum_{i=q,\bar{q},g} \left[\frac{d\hat{\sigma}_i}{du\,d\Omega_h}\otimes \widetilde{D}_{1,(0)}^{h_1 h_2/i}\right]\!(z_h; Q, \mu)}{\left[\sum_j \left(\frac{d\hat{\sigma}_j}{du\,d\Omega_h}\otimes D_1^{h_1/j}\right)\!(z_{h1}^{(0)}; Q, \mu)\right]\left[\sum_k \left(\frac{d\hat{\sigma}_k}{du\,d\Omega_h}\otimes D_1^{h_2/k}\right)\!(z_{h2}^{(0)}; Q, \mu)\right]}, \tag{3.9}$$
so that $C_{\text{raw}}(\mathbf{k}^*; P_h) = \mathcal{B}_{\text{QCD}}(P_h; Q)\left[\int d^3\mathbf{r}^*\, S_{12}(\mathbf{r}^*; P_h)|\Psi_{\mathbf{k}^*}^{(-)}(\mathbf{r}^*)|^2 + \mathcal{O}(\epsilon_{\text{femto}}^m)\right]$. Therefore, the **exact normalization factor** $\mathcal{N}(P_h; Q)$ in $C(\mathbf{k}^*; P_h) = \mathcal{N}\frac{E_1 E_2 (d^6\sigma/d^3\mathbf{P}_1 d^3\mathbf{P}_2)}{(E_1 d^3\sigma/d^3\mathbf{P}_1)(E_2 d^3\sigma/d^3\mathbf{P}_2)}$ is:
$$\mathcal{N}(P_h; Q) = \frac{\sigma_{\text{tot}}(Q)}{\mathcal{B}_{\text{QCD}}(P_h; Q)} = \frac{4(M_1+M_2)}{z_h Q^2 \mu_{12}^2}\,\frac{\left[\sum_j \left(\frac{d\hat{\sigma}_j}{du\,d\Omega_h}\otimes D_1^{h_1/j}\right)\!(z_{h1}^{(0)}; Q, \mu)\right]\left[\sum_k \left(\frac{d\hat{\sigma}_k}{du\,d\Omega_h}\otimes D_1^{h_2/k}\right)\!(z_{h2}^{(0)}; Q, \mu)\right]}{\sum_{i=q,\bar{q},g} \left[\frac{d\hat{\sigma}_i}{du\,d\Omega_h}\otimes \widetilde{D}_{1,(0)}^{h_1 h_2/i}\right]\!(z_h; Q, \mu)}. \tag{3.10}$$
(If constructed from $\Omega_h$-integrated cross sections $\frac{d^4\sigma}{dz_h d^3\mathbf{k}^*} / \left(\frac{d\sigma}{dz_{h1}}\frac{d\sigma}{dz_{h2}}\right)$, the exact normalization factor is simply $\mathcal{N}_{\Omega}(z_h; Q) = \frac{\left[\sum_j (\hat{\sigma}_j \otimes D_1^{h_1/j})(z_{h1}^{(0)})\right]\left[\sum_k (\hat{\sigma}_k \otimes D_1^{h_2/k})(z_{h2}^{(0)})\right]}{\sum_i (\hat{\sigma}_i \otimes \widetilde{D}_{1,(0)}^{h_1 h_2/i})(z_h)}$.)

At Born level ($e^+e^- \to \gamma^* \to q\bar{q}$, with flavor weights $w_q = w_{\bar{q}} = e_q^2/\sum_{q'} e_{q'}^2$, $\sum_{i=q,\bar{q}} w_i = 2$), Eq. (3.10) simplifies transparently to:
$$\mathcal{N}_{\text{LO}}(P_h; Q) = \sigma_0 \cdot \underbrace{\frac{3(1+\cos^2\theta_h)}{4\pi}\,\frac{M_1+M_2}{z_h Q^2 \mu_{12}^2}}_{\text{Jet-collimation geometry } \propto Q^{-2}} \cdot \underbrace{\frac{\left[\sum_{j=q,\bar{q}} w_j D_1^{h_1/j}(z_{h1}^{(0)};\mu)\right]\left[\sum_{k=q,\bar{q}} w_k D_1^{h_2/k}(z_{h2}^{(0)};\mu)\right]}{\sum_{i=q,\bar{q}} w_i \widetilde{D}_{1,(0)}^{h_1 h_2/i}(z_h;\mu)}}_{\text{Non-trivial single-jet QCD baseline ratio}}. \tag{3.11}$$

#### Explicit Resolution of Barrier 4: Why $\widetilde{D}_{1,(0)}^{h_1 h_2/i}(z_h;\mu) \not\propto D_1^{h_1/i}(z_{h1}^{(0)};\mu) D_1^{h_2/i}(z_{h2}^{(0)};\mu)$

Defining the dimensionful ($\mathrm{GeV}^{-3}$) partonic intra-jet correlation coefficient $\mathcal{C}_{\text{jet}}^{h_1 h_2/i}(z_h;\mu) \equiv \frac{\widetilde{D}_{1,(0)}^{h_1 h_2/i}(z_h;\mu)}{D_1^{h_1/i}(z_{h1}^{(0)};\mu)\, D_1^{h_2/i}(z_{h2}^{(0)};\mu)}$, Eqs. (3.9)-(3.11) isolate **four distinct, exact QCD mechanisms** that make $\mathcal{B}_{\text{QCD}}(P_h; Q) \neq 1$ even when $V_{12} = 0$ and quantum statistics are switched off:

1. **Collimated-Jet vs. $4\pi$ Event-Mixing Geometry ($\propto Q^2/\Lambda_{\text{had}}^2$):** In the numerator, once $h_1$ is detected along $\hat{\mathbf{n}}_h$, $h_2$ is already collimated within the same jet cone $\Delta\Omega_{\text{jet}} \sim \Lambda_{\text{had}}^2/(z_h Q)^2$, whereas the denominator correlates two independent $e^+e^-$ events whose jets are distributed over $4\pi$ with $\frac{3}{16\pi}(1+\cos^2\theta_h)$. This produces the exact $Q^2/\Lambda_{\text{had}}^2$ enhancement in $\mathcal{B}_{\text{QCD}}$ (and $1/Q^2$ in $\mathcal{N}$). Aligning the thrust/jet axis across mixed events removes this $Q^2$ geometric factor, leaving the $\mathcal{O}(1)$ intra-jet factors below.
2. **Single-Jet Longitudinal Momentum Conservation (Support & Sum-Rule Obstruction):** In a single fragmenting parton, $z_1 + z_2 = z_h \le 1$, forcing $\widetilde{D}_{1,(0)}^{h_1 h_2/i}(z_h;\mu) \equiv 0$ for $z_h > 1$, whereas $D_1^{h_1/i}(z_{h1}^{(0)}) D_1^{h_2/i}(z_{h2}^{(0)}) > 0$ up to $z_{ha}^{(0)} < 1$ (e.g. $z_h < 2$ for equal masses). Even for $z_h < 1$, Pitonyak et al.'s exact momentum sum rule $\sum_{h_1} \int_0^{1-z_2} dz_1\, z_1 D_1^{h_1 h_2/i}(z_1, z_2) = (1-z_2) D_1^{h_2/i}(z_2)$ proves rigorously that $D_1^{h_1 h_2/i}$ cannot factorize into a product of single-hadron FFs (which would yield $1 \cdot D_1^{h_2/i}(z_2)$ instead of $(1-z_2)D_1^{h_2/i}(z_2)$).
3. **Flavor-Sum Covariance & Local Quantum-Number Conservation:** The numerator sums over a single initiating parton flavor $\sum_i w_i \widetilde{D}_{1,(0)}^{h_1 h_2/i}$, whereas the denominator multiplies two independent flavor sums $(\sum_j w_j D_1^{h_1/j})(\sum_k w_k D_1^{h_2/k})$. Moreover, within a single parton jet, local charge, strangeness, and baryon-number conservation suppress same-sign/same-baryon pairs (e.g. $pp$, $\pi^+\pi^+$) and enhance opposite-charge/baryon-antibaryon pairs ($p\bar{p}$, $\pi^+\pi^-$) relative to independent single-hadron fragmentation.
4. **Single-vs.-Double DGLAP RG Scale Mismatch:** $\widetilde{D}_{1,(0)}^{h_1 h_2/i}(z_h;\mu)$ obeys a single homogeneous timelike DGLAP evolution in $z_h$, whereas $D_1^{h_1/j}(z_{h1}^{(0)};\mu) D_1^{h_2/k}(z_{h2}^{(0)};\mu)$ evolves as the product of two independent DGLAP trajectories in $z_{h1}^{(0)}$ and $z_{h2}^{(0)}$. Consequently, $\mathcal{C}_{\text{jet}}^{h_1 h_2/i}(z_h;\mu)$ depends nontrivially on $\mu$ and $\mathcal{B}_{\text{QCD}}(P_h; Q)$ exhibits genuine logarithmic QCD scaling violations in $Q$, while $\mathcal{N}(P_h; Q)$ itself is **strictly RG-scale ($\mu$) independent** (being a ratio of physical cross sections / FSI-free cross sections) and **strictly independent of $\mathbf{k}^*$** at leading order in $\epsilon_{\text{femto}}$.

This completely explains, from first-principles QCD factorization, why femtoscopic measurements in small systems ($e^+e^-$, $pp$) require dividing by a non-femtoscopic mini-jet baseline $B_{\text{non-femto}}(\mathbf{k}^*; P_h) = \mathcal{B}_{\text{QCD}}(P_h; Q)[1 + \mathcal{O}(\epsilon_{\text{femto}}^m)]$ to isolate the unit-normalized Koonin-Pratt correlation function $C(\mathbf{k}^*; P_h)$.
