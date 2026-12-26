# From dihadron fragmentation to a femtoscopic source: conditional matching and error bounds

## Abstract

We separate three questions in a single jet in $e^+e^-\to h_1h_2 X$. What follows from a matched two-body production amplitude? When can a two-point density be replaced by a local Koonin–Pratt (KP) source? What additional operator matching would justify evolving that source with a timelike fragmentation kernel? We prove a norm estimate for the first step, give sufficient integral tests for the second, and derive the scale cancellation for the third **conditional on** a common evolution law. An elastic zero-range model rules out a proposed uniform low-momentum error estimate even for an arbitrarily small fixed coherence ratio. Neither an all-orders QCD matching theorem nor an unconditional error exponent is claimed.

This paper replaces the [earlier manuscript](archive-20a19a9/FINAL_PROOF_MANUSCRIPT.md). Old numbers are used only for cross-reference. The statements below, not the earlier appendices or endorsements, define the results of this revision.

## 1. Observable and conventions

Use natural units. We consider distinguishable, stable, spin-zero hadrons of masses $M_a>0$ in a single elastic channel, without Coulomb forces. Write $k=|\mathbf k|$ in the pair rest frame (PRF), $E_a=\sqrt{M_a^2+k^2}$, $M_h=E_1+E_2$, $v^\pm=(v^0\pm v^3)/\sqrt2$. The total pair plus fraction is $z\in(0,1)$; $\zeta=(P_1^+-P_2^+)/P_h^+$, $P_h=P_1+P_2$. Keep $z$ away from endpoints for the hard expansion. The leading-power description at large hard scale $Q$ is an input, not a consequence of the smallness of $k$. Hold the hadronic matching prescription and cutoff $\Lambda_M$ fixed, with $k\ll\Lambda_M\lesssim\Lambda_{\rm had}\ll Q$ and energy below the first inelastic threshold. Write $\epsilon=k/\Lambda_{\rm had}$. Limits at fixed scattering length and limits in a family tuned to $ka_0=c\ne0$ are distinct.

**Kinematics.** Boost along the pair axis from a frame with $\mathbf P_{hT}=0$. The common longitudinal boost factor cancels in the plus fractions. Thus $\mathbf R_T=\mathbf k_T$ and $1+\zeta=2(E_1+k_z)/M_h$. Using $\partial_{k_z} E_a=k_z/E_a$ at fixed $\mathbf k_T$ gives

$$
J=\frac{\partial\zeta}{\partial k_z}
=\frac{2(E_1+k_z)(E_2-k_z)}{E_1 E_2 M_h}
=\frac{(1-\zeta^2)M_h}{2E_1 E_2}>0. \tag{1}
$$

Use the number-density convention $D_i\,dz\,d\zeta\,d^2R_T$ for the extended dihadron fragmentation function (extDiFF). In PRF variables $\widetilde D_i=J D_i$ is a density per $dz\,d^3k$; a prefactor $1/(1-\zeta^2)$ cancels in this convention. A relative flux correction need not be an additive correction of the same order to a large correlation.

**Hard input H.** In a chosen factorization scheme assume the differential cross section $Y=d\sigma/(dz_h\,d^3k)$ obeys

$$
Y=\sum_i H_i\otimes\widetilde D_i+e_H,\qquad
(H\otimes F)(z_h)=\int_{z_h}^1\frac{du}{u}H(z_h/u)F(u). \tag{2}
$$

Here $z_h$ is the observed scaling fraction, $i$ runs over active quarks, antiquarks and gluons, and $H_i$ includes the overall hard normalization. Keep the hard remainder $e_H$ explicit. All convolutions below are assumed to exist, including any endpoint subtractions; they must also exist for the required spatial moments. Interchanges involving a distribution require convergence in its test-function topology, not just integrability at each $u$.

## 2. What the matching must supply

Fix $i,z$ and factorization scale $\mu$ temporarily. The following is one sufficient amplitude-level hypothesis in a **positive, regulated representation**. It is not an assertion that an arbitrary subtracted fragmentation function has this representation.

**Matching input M.** On a common spectator space with a positive $\sigma$-finite measure $d\nu(X)$, suppose $\widetilde D=\|A\|_X^2$, where the norm is in $L^2(d\nu)$. Absorb flux, spin/color weights when positive, and changes of phase-space measure into $A$. Assume matched production profiles $g_X(\mathbf x)$ independent of the external $\mathbf k$ within the chosen model and a scattering wave $\Psi_{\mathbf k}$ of unit incident amplitude such that

$$
A_X(\mathbf k)=a_X(\mathbf k)+b_X(\mathbf k),\qquad
a_X=\int d^3x\,\Psi_{\mathbf k}^*(\mathbf x)g_X(\mathbf x),\qquad
\|b\|_X\le d(\mathbf k). \tag{3}
$$

The **content** of matching is a prescribed $g$ (not fitted separately at each $k$) and an independently controlled $d$. Defining $b$ by subtraction gives no small parameter. We require joint measurability and

$$
\int d\nu(X)\left[\int d^3x\,|g_X(\mathbf x)|(1+|\Psi_{\mathbf k}(\mathbf x)|)\right]^2<\infty.
$$

Bounds intended along a tuned family must be checked along that family; nothing here guarantees independence of the profiles from the scattering length or from a change of EFT scheme. A positive baseline is a separate assumption below.

### 2.1 From a production vertex to (3): a sufficient error budget

The intended starting point is the cut fragmentation correlator with future-pointing gauge links. A proposed matching prescription would isolate the last two-hadron reducible ladder; the amputated two-particle-irreducible (2PI) production vertex and any spectator remainder must then be matched in the *same* scheme. Here is a precise way of propagating errors if such a reduction is available.

In an instantaneous elastic model let $U_t$ propagate the earlier hadron freely over $|t|$; for example its momentum multiplier is $\exp[-i(\sqrt{M_{\rm first}^2+\mathbf q^2}-M_{\rm first})|t|]$. Suppose the retained pole contribution to $A$ is

$$
\int dt\,e^{i\omega_k(t)|t|}\,T_k[G_k(t)],\qquad
(T_k G)_X=\int d^3x\,\Psi_{\mathbf k}^*(\mathbf x)G_X(\mathbf x),\quad
G_k(t)=U_t\Gamma_k(t),
$$

where $\Gamma_k$ is the reduced production profile, $\omega_k(t)=E_{\rm first}-M_{\rm first}$, with the earlier species selected by the sign of $t$. This representation is an assumption about the pole projection. Set $g=\int G_0(t)dt$. Assume the integrals and the interchange with $T_k$ exist absolutely in the relevant norms. If the discarded part has norm at most $d_{\rm rest}$, subtraction, Minkowski's inequality and $|e^{ix}-1|\le |x|$ give

$$
d(k)=d_{\rm rest}(k)+\int dt\,\|T_k[G_k(t)-G_0(t)]\|_X
+\frac{k^2}{2M_{\min}}\int dt\,|t|\,\|T_k G_0(t)\|_X. \tag{4}
$$

Indeed $0\le\omega_k(t)=k^2/(E_{\rm first}+M_{\rm first})\le k^2/(2M_{\min})$. Equation (4) is an upper bound usable in (3), not a rate unless the weighted integrals are controlled. One may bound each $\|T_k G\|_X$ by $\int d^3x\,|\Psi_{\mathbf k}(\mathbf x)|\,\|G(\mathbf x)\|_X$. Even with fixed production support this need not stay bounded near unitarity.

### 2.2 What is not implied by the pole model

* **Real time.** A spectral gap alone cannot bound a cut by $e^{-m|t|}$ in Minkowski time. For $s>0$, $\int_m^\infty e^{-s(E-m)}e^{-iEt}dE=e^{-imt}/(s+it)$. Retardation, negative-energy poles, inelastic cuts and off-shell residues require estimates or matching counterterms. A factor $\mathbf q^2/M_a^2$ at internal momentum $|\mathbf q|\sim R_s^{-1}$ is controlled by $1/(M_aR_s)^2$, not by $k^2/M_a^2$. Here $R_s$ is a characteristic separation. Keep such effects in (4) unless already matched.
* **Spectators.** For constants $C>1$ and $0<c_0<1$ with $Ck<c_0\Lambda_{\rm had}$, split the spectator momentum magnitude into $p\le Ck$, $Ck<p<c_0\Lambda_{\rm had}$ and $p\ge c_0\Lambda_{\rm had}$. The middle interval includes $p=\sqrt{k\Lambda_{\rm had}}$ at sufficiently small $k$. For a disjoint partition of final states the squared remainder norms add; for overlapping diagrams use the triangle inequality. For example, if the angular and other integrations in the soft squared norm leave an integrand bounded by $L p^{2-2\beta}dp$ with uniform $L$ and $\beta<3/2$, that **squared norm** is at most $L(Ck)^{3-2\beta}/(3-2\beta)$. This controls neither interference nor the other intervals by itself. Multiple spectators require a joint partition or an inclusive bound. No universal triangle exponent or automatic angular cancellation follows.
* **Gauge links.** For a color singlet matrix $I/\sqrt{N_c}$, the color monopole commutator vanishes. This is not a contour deformation or a cancellation theorem for soft exchanges in the presence of a measured pair. In particular $W^\dagger P W=P$ does not follow from $W^\dagger W=I$ for a noncommuting measurement $P$. Ward identities, cut sums, and the absence or factorization of pinches have to be established for the proposed insertion. A universal lower bound $2m_\pi$ on all QCD exchange thresholds is not assumed.
* **Positivity.** With metric $(+---)$ take $(\gamma^0)^\dagger=\gamma^0$, $(\gamma^j)^\dagger=-\gamma^j$ for spatial $j$, so $\gamma^\pm=(\gamma^0\pm\gamma^3)/\sqrt2$ obey $(\gamma^+)^\dagger=\gamma^-$. For $\Lambda_+=\gamma^-\gamma^+/2$, these adjoint conventions and the Clifford algebra give $\Lambda_+^2=\Lambda_+=\Lambda_+^\dagger$ and $\gamma^0\gamma^+=\sqrt2\Lambda_+^\dagger\Lambda_+$. It is the Dirac-adjoint bilinear that is nonnegative, not $\gamma^+$ itself. Neither a nonzero threshold overlap nor positivity after $\overline{\rm MS}$ subtractions follows from this identity.

## 3. Theorem 1A — density representation with an absolute error bound

Under M define the unnormalized kernel and its reference normalization by

$$
\mathcal F(\mathbf x,\mathbf y)=\int d\nu(X)\,g_X(\mathbf x)g_X^*(\mathbf y),\qquad
B=\iint d^3x\,d^3y\,\mathcal F(\mathbf x,\mathbf y)
=\int d\nu(X)\left|\int d^3x\,g_X(\mathbf x)\right|^2. \tag{5}
$$

Assume $B>0$, i.e. the zero-momentum overlap does not vanish almost everywhere. Set $\rho=\mathcal F/B$ and use $\langle v,Kv\rangle$ for the convergent integral of $v^*(\mathbf x)K(\mathbf x,\mathbf y)v(\mathbf y)$. Then

$$
\begin{aligned}
C_0&=\langle\Psi_{\mathbf k},\rho\Psi_{\mathbf k}\rangle,\qquad \delta=d/\sqrt B,\\
\widetilde D/B&=C_0+e_A,\qquad |e_A|\le 2\sqrt{C_0}\,\delta+\delta^2. \tag{6}
\end{aligned}
$$

**Proof.** The spectator measure and the spatial Lebesgue measures are $\sigma$-finite. Apply Tonelli to $h_X(\mathbf x)h_X(\mathbf y)$ with $h_X=|g_X|(1+|\Psi_{\mathbf k}|)$. Its triple integral equals the finite quantity in M. This majorant permits Fubini in (5) and for the wave pairing; the kernel need only be defined almost everywhere. For any probe satisfying the same integrability condition in place of the wave, the pairing is an integral of a squared modulus. This gives a Hermitian positive semidefinite form on admissible probes and $\|a\|_X^2=B C_0$. Expand $\|a+b\|_X^2$ and use $|\langle a,b\rangle_X|\le\|a\|_X\|b\|_X$. This proves (6), including at a zero of $a$. The constant probe $1$ denotes an integral, not a normalizable Hilbert vector. We do not identify $\langle1,\rho1\rangle=1$ with a trace. For a trace-class realization on $L^2$ it suffices additionally that $\int\|g_X\|_2^2 d\nu<\infty$: the profile map is then Hilbert–Schmidt and its product with its adjoint is trace class.

If $d\le r\|a\|_X$, (6) gives $|e_A|\le C_0(2r+r^2)$. For $C_0=O(\epsilon^{-2})$ and a vanishing absolute target $O(\epsilon^m)$ with $m>0$, $r=O(\epsilon^{m+2})$ suffices. The distinction is sharp in general: $a=1/\epsilon$, $A=(1+\epsilon^2)/\epsilon$, $B=1$ give a relative amplitude error $\epsilon^2$ but an absolute squared error $2+\epsilon^2$. This example tests the inference, not a specific QCD channel.

### 3.1 Scheme changes

Consider a unitary $U$ acting on the relative space. Restrict to transformations for which all pairings below exist and the adjoint moves through them (e.g. finite-rank perturbations of the identity with sufficiently regular localized vectors). Under $g_X'=Ug_X$ and $\Psi'=U\Psi$, the unnormalized pairing is invariant. For a **fixed** reference probe,

$$
\mathcal F'=U\mathcal F U^\dagger,\qquad B'=\langle1,\mathcal F'1\rangle,\qquad
\rho'=\frac{B}{B'}U\rho U^\dagger\quad(B'>0). \tag{7}
$$

Thus $B'C_0'=BC_0$, not necessarily $C_0'=C_0$. A zero $B'$ invalidates this normalization. Transforming the probe as well is a different convention.

For example in units of length $R=1$, let $\phi=(4\pi)^{-3/2}e^{-x^2/4}$, $\chi=(\pi h^2)^{-3/4}e^{-x^2/(2h^2)}$, $h>0$, $x=|\mathbf x|$. Take $\mathcal F=|\phi\rangle\langle\phi|$ and $U=I-2|\chi\rangle\langle\chi|$. Since $\int\phi=1$ and $\|\chi\|_2=1$, $B=1$ and Gaussian integration gives $B'=[1-2(2h^2/(2+h^2))^{3/2}]^2$, about $0.9960337542$ at $h=0.1$.

## 4. Theorem 1B — a sufficient diagonal reduction, not an equivalence

Write $\mathbf x=\mathbf r+\mathbf s/2$, $\mathbf y=\mathbf r-\mathbf s/2$, with unit absolute Jacobian. Put $w(\mathbf r,\mathbf s)=\rho(\mathbf x,\mathbf y)$ and

$$
S(\mathbf r)=\int d^3s\,w(\mathbf r,\mathbf s),\qquad
C_{\rm KP}=\int d^3r\,S(\mathbf r)|\Psi_{\mathbf k}(\mathbf r)|^2. \tag{8}
$$

By (5), $w\in L^1(\mathbb R^3\times\mathbb R^3)$ and $w(\mathbf r,-\mathbf s)=w(\mathbf r,\mathbf s)^*$ a.e. (since $B>0$ is real), so by Fubini $S$ is real a.e., integrable and integrates to one. It is the zero-relative-momentum Wigner slice, **not** the spatial diagonal $\rho(\mathbf r,\mathbf r)$. Positivity of the form does not ensure $S\ge0$: for a real profile made of two disjoint identical nonzero nonnegative compact bumps centered at $\pm\mathbf a$ with opposite unequal weights, only negative cross terms contribute at the midpoint (take even smooth bumps supported in balls of radius less than $|\mathbf a|$), making $S(\mathbf r)<0$ on an open neighborhood of $\mathbf r=\mathbf 0$ by continuity (so $S\ge0$ fails even a.e.). Its integral overlap is nonzero.

Assume also $\iint |w|\,|\Psi_{\mathbf k}(\mathbf r)|^2 d^3r\,d^3s<\infty$. With $P(\mathbf r,\mathbf s)=\Psi_{\mathbf k}^*(\mathbf x)\Psi_{\mathbf k}(\mathbf y)$,

$$
\begin{aligned}
|C_0-C_{\rm KP}|&\le E_{\rm diag}:=\iint d^3r\,d^3s\,|w|\,|P(\mathbf r,\mathbf s)-P(\mathbf r,0)|,\\
|\widetilde D/B-C_{\rm KP}|&\le 2\sqrt{C_0}\delta+\delta^2+E_{\rm diag}. \tag{9}
\end{aligned}
$$

**Proof and usable criteria.** When $\iint |w|\,|P(\mathbf r,\mathbf s)|\,d^3r\,d^3s<\infty$ (guaranteed under M), subtracting (8) from (6)'s leading pairing via Fubini and applying the triangle inequality gives the first line of (9); combining with (6) gives the second. Define the absolute relative moments $M_j^{(s)}=\iint |w|\,|\mathbf s|^j\,d^3r\,d^3s$. Suppose that for $w$-a.e. $(\mathbf r,\mathbf s)$ the wave $\Psi=\Psi_{\mathbf k}$ is $C^1$ on a neighborhood of the closed segment $[\mathbf r-\mathbf s/2,\mathbf r+\mathbf s/2]$ with uniform bounds $|\Psi|\le L_0$ and Euclidean gradient norm $\|\nabla\Psi\|\le L_1$ on that segment. Writing $P(\mathbf r,\mathbf s)-P(\mathbf r,0)=[\Psi^*(\mathbf r+\mathbf s/2)-\Psi^*(\mathbf r)]\Psi(\mathbf r-\mathbf s/2)+\Psi^*(\mathbf r)[\Psi(\mathbf r-\mathbf s/2)-\Psi(\mathbf r)]$ and bounding each increment along its half-segment of length $|\mathbf s|/2$ gives $|P(\mathbf r,\mathbf s)-P(\mathbf r,0)|\le L_0L_1|\mathbf s|$, hence $E_{\rm diag}\le L_0L_1 M_1^{(s)}$ whenever $M_1^{(s)}<\infty$.

If in addition $M_2^{(s)}<\infty$ and $\Psi$ is $C^2$ on a neighborhood of $[\mathbf r-\mathbf s/2,\mathbf r+\mathbf s/2]$ for $w$-a.e. $(\mathbf r,\mathbf s)$ with uniform Hessian operator-norm bound $\|\nabla^2\Psi\|_{\rm op}\le L_2$ (so $|\mathbf u^T(\nabla^2\Psi)\mathbf u|\le L_2|\mathbf u|^2$ for all $\mathbf u\in\mathbb R^3$), set $f(t)=P(\mathbf r,t\mathbf s)$ for $t\in[-1,1]$, with $\mathbf x_t=\mathbf r+t\mathbf s/2$ and $\mathbf y_t=\mathbf r-t\mathbf s/2$. Then $f'(0)=-i\sum_a s^a K^a(\mathbf r,\mathbf k)$ with $K^a=\operatorname{Im}(\Psi^*\partial_a\Psi)$ evaluated at $\mathbf r$, and twice differentiating gives

$$
|f''(t)|=\left|\tfrac14(\mathbf s^T\nabla^2\Psi^*(\mathbf x_t)\mathbf s)\Psi(\mathbf y_t)-\tfrac12(\mathbf s\cdot\nabla\Psi^*(\mathbf x_t))(\mathbf s\cdot\nabla\Psi(\mathbf y_t))+\tfrac14\Psi^*(\mathbf x_t)(\mathbf s^T\nabla^2\Psi(\mathbf y_t)\mathbf s)\right|\le\tfrac12(L_0L_2+L_1^2)|\mathbf s|^2.
$$

By Taylor's theorem with integral remainder, $|f(1)-f(0)-f'(0)|=|\int_0^1(1-t)f''(t)\,dt|\le\tfrac14(L_0L_2+L_1^2)|\mathbf s|^2$. Because $M_0^{(s)}=\|w\|_1<\infty$ and $M_2^{(s)}<\infty$ imply $M_1^{(s)}\le\sqrt{M_0^{(s)}M_2^{(s)}}<\infty$ by Cauchy–Schwarz (and $|K^a|\le L_0L_1$ on the relevant midpoints, so $\iint |w|\,|s^a K^a|\,d^3r\,d^3s<\infty$), Fubini lets us set $S_a^{(1)}(\mathbf r)=-i\int d^3s\,s^a w(\mathbf r,\mathbf s)$ (real a.e. for Hermitian $w$) and obtain

$$
\left|C_0-C_{\rm KP}-\int d^3r\sum_a K^a(\mathbf r,\mathbf k)S_a^{(1)}(\mathbf r)\right|\le\tfrac14(L_0L_2+L_1^2)M_2^{(s)}.
$$

Whenever the integrated linear term vanishes—in particular if $w$ is even in $\mathbf s$ a.e. (which with Hermiticity means $w$ is real and even in $\mathbf s$ a.e., so $S_a^{(1)}=0$ a.e.; equivalently, change variables $\mathbf s\mapsto-\mathbf s$ to average $P(\mathbf r,\pm\mathbf s)$ **before** taking the absolute value)—this reduces to

$$
|C_0-C_{\rm KP}|\le\tfrac14(L_0L_2+L_1^2) M_2^{(s)}. \tag{10}
$$

These estimates require the stated finite moments and regularity. Hermiticity alone is not evenness, and (10) bounds the signed integral, not $E_{\rm diag}$. For a desired vanishing rate $T(\epsilon)$ it suffices that the amplitude bound and one applicable diagonal bound each be $O(T)$. All constants may depend on the wave and must be tracked in a family. A wave singular on the support of $w$ (such as the global $1/r$ wave) requires a separate argument.

## 5. Exact checks in a Gaussian zero-range model

Take $R_s>0$, $0<\eta\le1$, $\ell=2R_s\eta$, $G_b(\mathbf r)=(2\pi b^2)^{-3/2}\exp[-r^2/(2b^2)]$. Let

$$
w(\mathbf r,\mathbf s)=G_{R_s}(\mathbf r)G_\ell(\mathbf s).
$$

Then $S=G_{R_s}$. In $(\mathbf x,\mathbf y)$ the kernel is proportional to $e^{-a(x^2+y^2)}e^{b\mathbf x\cdot\mathbf y}$ with $a=1/(8R_s^2)+1/(2\ell^2)$ and $b=1/\ell^2-1/(4R_s^2)\ge0$. Expanding the last exponential into tensor powers gives a positive sum of outer products (integrable Gaussian domination follows from $2a>b$). Thus this is a positive normalized model. At $\eta=1$ it has rank one. The diagonal limit $\eta\downarrow0$ is distributional.

Use the zero-range elastic wave $\Psi_{\mathbf k}(\mathbf x)=e^{i\mathbf k\cdot\mathbf x}+f(k)^*e^{-ikx}/x$, $f(k)=(-1/a_0-ik)^{-1}$, for real nonzero $a_0$. This is an idealized test, not a claim about distances below a finite EFT cutoff. At $k=0$ and fixed $a_0$ write $f_0=-a_0$. Then

$$
C_0(0)=1+2(f_0/R_s)A(\eta)+(f_0/R_s)^2 B_G(\eta),\qquad
A(\eta)=\sqrt{\frac{2}{\pi(1+\eta^2)}},\quad
B_G(\eta)=\frac{1-4\arctan(\eta)/\pi}{1-\eta^2}. \tag{11}
$$

The KP value replaces $A,B_G$ by $A(0),1$; $B_G(1)=1/\pi$ follows by continuity (and directly at $q=0$ from independence of $\mathbf X,\mathbf Y$, giving $\mathbb E[1/(|\mathbf X||\mathbf Y|)]=(\mathbb E[1/|\mathbf X|])^2=1/(\pi R_s^2)$).

**Derivation.** Regard $(\mathbf X,\mathbf Y)$ as a joint Gaussian with density $w$ in the original two positions. Each component has variance $p=R_s^2(1+\eta^2)$ and corresponding covariance $q=R_s^2(1-\eta^2)$. Radial integration gives $\mathbb E[1/|\mathbf X|]=\sqrt{2/(\pi p)}$. Conditional on $\mathbf X$, the second vector has mean $(q/p)\mathbf X$ and covariance $vI$, $v=(p^2-q^2)/p$. For a Gaussian with mean of magnitude $m$ and variance $vI$, angular integration of $1/r$ gives $\operatorname{erf}(m/\sqrt{2v})/m$ (integrate the difference of the shifted radial Gaussians, using continuity at zero). Therefore for $q>0$,

$$
\mathbb E\frac1{|\mathbf X||\mathbf Y|}
=\frac{\sqrt{2/\pi}}{q\sqrt p}\int_0^\infty e^{-r^2/(2p)}\operatorname{erf}\left(\frac{qr}{\sqrt{2p(p^2-q^2)}}\right)dr
=\frac{2}{\pi q}\arcsin(q/p)=\frac{B_G(\eta)}{R_s^2}.
$$

For the second equality differentiate the integral with respect to the coefficient of $r$ in the error function: $\partial_b\int_0^\infty e^{-a r^2}\operatorname{erf}(br)dr=1/[\sqrt\pi(a+b^2)]$ for $a>0$, and integrate from $b=0$. The identity $\arcsin[(1-\eta^2)/(1+\eta^2)]=\pi/2-2\arctan\eta$ finishes the calculation.

**Two obstructions.** First, $B_G=1-4\eta/\pi+O(\eta^2)$. Even a small fixed positive $\eta$ generally gives a nonzero offset at fixed $a_0$; for example take $f_0=R_s$ and sufficiently small $\eta$. Both correlations are continuous at zero by Gaussian domination. At $\eta=1$ no nonnegative unit-mass $L^1$ source independent of $f_0$ can reproduce (11) for a whole interval of $f_0$: matching coefficients forces the variance of $1/r$ to be zero, hence support on a sphere of Lebesgue measure zero (namely $r=\sqrt{\pi}R_s$, where any probability measure supported on that sphere reproduces (11) for all $f_0\in\mathbb R$ but is not in $L^1$). This last argument does not exclude signed sources or fits at one value of $f_0$.

Second, take $a_0=c/k$ for fixed real $c\ne0$, $k>0$, holding $R_s,\eta$ fixed. Then $k^2|f|^2=c^2/(1+c^2)$. Multiply the **full finite-momentum** wave by $k$ before taking the limit. Its plane part vanishes and its modulus is bounded by $k_{\max}+1/x$ for $0<k\le k_{\max}$. The products of these bounds are integrable under both the joint and diagonal measures (the latter has finite $\mathbb E[1/r^2]$). Dominated convergence gives

$$
\boxed{\lim_{k\downarrow0}(kR_s)^2(C_0-C_{\rm KP})
=\frac{c^2}{1+c^2}\,[B_G(\eta)-1].} \tag{12}
$$

At $c=1$, $\eta=0.01$, the limit is $-0.00631661719\ldots$. This is a small fractional change to a large leading term, not a vanishing absolute error. One must not insert $f(k)\sim1/k$ into a threshold expansion with a remainder proved only at fixed $f_0$. A small fixed emission-time ratio or a weak fixed interaction likewise supplies no rate in $k$ by itself. No quadrature formula for combining coherence and time is assumed.

### 5.1 A joint-limit criterion for this model only

Keep $c\ne0$ real and fixed, $R_s$ fixed, $u=kR_s\downarrow0$, and now allow $\eta=\eta(u)\downarrow0$. With $\lambda=k f(k)^*=(-1/c+i)^{-1}$, the stronger statement is

$$
u^2(C_0-C_{\rm KP})=-\frac{4|\lambda|^2}{\pi}\eta+O(\eta^2+u^2\eta). \tag{12a}
$$

Here is a uniform estimate, since (12) at fixed $\eta$ alone does not imply (12a). Measure positions in units of $R_s$. Write $X=Z+\eta W$, $Y=Z-\eta W$ with independent standard three-dimensional Gaussian vectors $Z,W$; let $x=|X|$, $y=|Y|$, $l=\sqrt{1+\eta^2}$, $n=\mathbf k/k$. KP uses the same $Z$ at both arguments. Use the scaled wave $u e^{iu n\cdot X}+\lambda e^{-iux}/x$.

* The plane-plane difference is $u^2(e^{-2u^2\eta^2}-1)$, bounded in modulus by $2u^4\eta^2$.
* In the mixed expectation $\mathbb E[e^{-iu(x+n\cdot Y)}/x]$, replacing $Y$ by $X$ costs at most $u\sqrt{\mathbb E|Y-X|^2\,\mathbb E[x^{-2}]}\le\sqrt{12}\,u\eta$ by Cauchy–Schwarz, since $Y-X=-2\eta W$ gives $\mathbb E|Y-X|^2=12\eta^2$, $\mathbb E[|Z|^{-2}]=1$ gives $\mathbb E[x^{-2}]=l^{-2}$, and $l\ge1$. Now $X$ has the law of $lZ$. Replacing $l$ by one in the denominator and phase costs at most $(1-1/l)\mathbb E[1/|Z|]+2u(l-1)\le(1/2+u)\eta^2$, using $\mathbb E[1/|Z|]=\sqrt{2/\pi}<1$ and $1-1/l\le l-1=\eta^2/(l+1)\le\eta^2/2$. Since $|\lambda|=|c|/\sqrt{1+c^2}<1$, the two mixed terms together multiply this combined bound by $2u|\lambda|$, contributing at most $2u|\lambda|[\sqrt{12}\,u\eta+(1/2+u)\eta^2]$.
* Exchange symmetry makes the spherical expectation real. Replacing $\cos[u(x-y)]$ by one costs at most $u^2\mathbb E[|X-Y|^2/(xy)]/2$ (via $0\le 1-\cos\theta\le\theta^2/2$ and $|x-y|\le|X-Y|$). Since $1/(xy)\le(x^{-2}+y^{-2})/2$ and $(X,Y)\stackrel{d}{=}(Y,X)$, the expectation is bounded by $\mathbb E[|X-Y|^2/x^2]$. Conditional on $X$, the vector $W$ has mean $\eta X/l^2$ and covariance $l^{-2}I$, so $X-Y=2\eta W$ has mean $2\eta^2 X/l^2$ and covariance $4\eta^2 I/l^2$. Hence $\mathbb E[|X-Y|^2\mid X]=4\eta^4 x^2/l^4+12\eta^2/l^2$; dividing by $x^2$ and using $\mathbb E[x^{-2}]=l^{-2}$ gives $\mathbb E[|X-Y|^2/x^2]=4\eta^2(3+\eta^2)/l^4\le12\eta^2$, since $3+\eta^2\le 3(1+\eta^2)^2$. Thus the cosine replacement costs at most $6|\lambda|^2 u^2\eta^2$. The remaining spherical difference is exactly $|\lambda|^2[B_G(\eta)-1]$.

Using $\pi/4-\arctan\eta=\arctan[(1-\eta)/(1+\eta)]$, we can write $B_G(\eta)=\frac{4}{\pi(1+\eta)^2}\int_0^1\frac{ds}{1+s^2[(1-\eta)/(1+\eta)]^2}$, which is manifestly $C^\infty$ on $[0,1]$; since $B_G(0)=1$ and $B_G'(0)=-4/\pi$, Taylor's theorem gives $B_G(\eta)-1=-4\eta/\pi+O(\eta^2)$ uniformly for $0<\eta\le1$. Combining all bounds for $0<u,\eta\le1$ (where $u^4\eta^2\le\eta^2$, $u\eta^2\le\eta^2$, $u^2\eta^2\le u^2\eta$, and $|\lambda|<1$) proves (12a). Consequently, along this family with $\eta(u)\in(0,1]$, $\eta(u)\downarrow0$ and positive $T(u)\to0$, the **diagonal error alone** is $O(T(u))$ if and only if $\eta(u)=O(u^2T(u))$: the ratio of its absolute value to $\eta/u^2$ tends to $4|\lambda|^2/\pi>0$. (Even without assuming $\eta(u)\downarrow0$, strict concavity of $\arctan$ on $[0,1]$ implies $B_G(\eta)<1$ on $(0,1]$; along any subsequence $u_n\downarrow0$ with $\eta(u_n)\ge\eta_0>0$, the uniform bounds above give $\liminf_n u_n^2|C_0-C_{\rm KP}|\ge|\lambda|^2\inf_{\eta\in[\eta_0,1]}[1-B_G(\eta)]>0$, so neither condition holds.) The equivalence does not include matching errors, different sources or other scattering regimes.

## 6. Theorem 2 — a baseline ratio, not a unique image

Restore parton indices. For this section it suffices to have $\widetilde D_i=\langle\Psi,\mathcal F_i\Psi\rangle+E_i$ with absolutely convergent spatial pairings. In all cases require absolute integrability in both positions, both without a weight and weighted by $|\Psi(\mathbf x)\Psi(\mathbf y)|$, for each kernel and their hard combination. Use $B_i=\langle1,\mathcal F_i1\rangle$ also when M is not available. Under M, the unnormalized expansion of the squared norm gives $|E_i|\le 2\|a_i\|_X d_i+d_i^2$ even when $B_i=0$. Only for $B_i>0$ do we write $E_i=B_i e_{A,i}$ as in (6). A nonzero total denominator need not imply nonzero individual baselines. In a signed subtraction scheme this decomposition and its error require independent matching. Suppose the same wave applies to every term at fixed $\mathbf k$, the convolutions commute with the indicated pairings, and

$$
\mathcal N=\sum_i H_i\otimes\mathcal F_i,\qquad
D=\sum_i H_i\otimes B_i=\langle1,\mathcal N1\rangle\ne0.
$$

Then the ratio to the specified no-rescattering threshold reference is

$$
\frac{Y}{D}=\left\langle\Psi,\frac{\mathcal N}{D}\Psi\right\rangle
+\frac{e_H+\sum_i H_i\otimes E_i}{D}. \tag{13}
$$

This follows by linearity in (2); a uniform error bound also needs control of $1/D$. The zero-momentum Wigner slice of $\mathcal N/D$ integrates to one. With real hard weights and Hermitian kernels it is real but not necessarily nonnegative. The same diagonal subtraction as in (9) applies to this combined kernel if it is additionally absolutely integrable with weight $|\Psi((\mathbf x+\mathbf y)/2)|^2$; it does not require positivity. For hard kernels that are finite signed measures one can bound the convolution errors by integrating absolute errors against total variation (including the convolution measure). Plus-distributions instead require bounds on **differences** of their test functions at the endpoint. A small pointwise bound on $E_i$ alone is not enough.

$D$ need not be an experimentally measured mixed-event denominator or a product of two single-hadron yields. It can depend on (7). Even with known $D$ the normalized source is not necessarily identifiable: for free distinguishable particles $|\Psi|^2=1$, and every integrable perturbation of $S$ with zero integral is invisible to KP. There is no universal inverse or general singular-value law asserted here.

## 7. Evolution: an explicit additional hypothesis

Define $F_i(\mathbf r)=\int d^3s\,\mathcal F_i(\mathbf r+\mathbf s/2,\mathbf r-\mathbf s/2)$, so $B_i=\int F_i$. Let a dot mean $d/d\ln\mu^2$ at fixed $Q,\Lambda_M$ and fixed spatial arguments. **RG input R** is the following common evolution with an associative Mellin convolution and a scale-independent wave:

$$
\dot{\mathcal F}_i=\sum_j P^{(T)}_{ji}\otimes\mathcal F_j,\qquad
\dot H_j=-\sum_i H_i\otimes P^{(T)}_{ji}. \tag{14}
$$

Here $ji$ denotes daughter $j$ from parent $i$. **Interchanges required in R.** Assume differentiability in a space where the convolution product rule holds, including for $H_i\otimes\mathcal F_i$. Let $\Pi$ denote the linear spatial projection to $F$, to $B$, or, when used, to the second moment $M$ of (16). Require, on the kernels in question, both

$$
\Pi(\dot{\mathcal F}_i)=\frac{d}{d\ln\mu^2}(\Pi\mathcal F_i),\qquad
\Pi(P^{(T)}_{ji}\otimes\mathcal F_j)=P^{(T)}_{ji}\otimes(\Pi\mathcal F_j)
\quad\text{for each }i,j.
$$

These are distinct hypotheses, in addition to the hard-kernel interchanges of §6. They apply to linear projections, **not** to division by a baseline. For ordinary kernels a sufficient condition for the second equality at fixed $z$ is joint absolute integrability of $P^{(T)}_{ji}(z/u)\mathcal F_j/u$ in $u$ and the projected spatial variables, including the corresponding moment weight. For the first equality one can, for example, dominate the spatially weighted scale difference quotients by an integrable function and require their pointwise convergence almost everywhere to the corresponding derivative. For distributional kernels require the spatial integrations of longitudinal test functions to converge in the topology of §1 in which the kernel acts continuously, with endpoint subtractions included. Existence of the two iterated integrals alone does not guarantee their equality.

A sufficient operator input for the first equation is a common counterterm $\mathcal F_{\rm bare}=Z\otimes\mathcal F$ with no extra mixing and $(-Z^{-1}\otimes\dot Z)_{ij}=P^{(T)}_{ji}$: differentiate at fixed bare quantities. This input has **not** been derived here. The usual physical final-state cut does not by itself establish it for an amputated 2PI insertion. One must analyze additional contact terms, operator mixing and matching coefficients. Normalizing an interpolating field at its pole does not prove a statement about all its off-shell insertions. Nor can one infer a short-distance spatial density by Fourier transforming a momentum probability without amplitude phases. Integration over relative momentum and a fixed-separation projection are different operations.

**Consequence of R.** The product rule yields $\dot{\mathcal N}=0$ by associativity and relabeling indices, hence $\dot D=0$ and $\partial_{\ln\mu^2}(\mathcal N/D)=0$. These are identities for the retained terms, not claims about unmatched remainders. Applying the two interchanges in order gives $\dot{(\Pi\mathcal F_i)}=\Pi\dot{\mathcal F}_i=\sum_j P^{(T)}_{ji}\otimes(\Pi\mathcal F_j)$. For $B_i(z)\ne0$ the quotient rule gives $\dot S_i=(\dot F_i-S_i\dot B_i)/B_i$ at $z$. Where the daughter ratios $S_j=F_j/B_j$ are also well defined over the convolution support, this becomes

$$
\dot S_i(\mathbf r;z)=\frac1{B_i(z)}\sum_j\int_z^1\frac{du}{u}
P^{(T)}_{ji}(z/u)B_j(u)[S_j(\mathbf r;u)-S_i(\mathbf r;z)]. \tag{15}
$$

A common profile independent of $u,j$ is sufficient for a fixed point. No converse is inferred. For diagonal splitting kernels, if the profile is locally Lipschitz in $u$ near $z$ and $B_i(u)$ is locally bounded and continuous there, the difference vanishes at least linearly, removing a simple plus singularity with regular prefactor. No cancellation for arbitrary off-diagonal kernels is asserted.

**Conditional scale variation.** If the absolute second moments exist and the interchanges remain valid, let $M_i=\int d^3r\,r^2 F_i/6$. For constant Born weights $w_i$ after removing common hard factors, at $\mu=Q$ put $D_w=\sum_i w_i B_i\ne0$, $R_w^2=\sum_i w_i M_i/D_w$. At fixed $z$ and fixed active species, assuming the only $Q$ dependence of $M_i,B_i$ is via evolution,

$$
\frac{dR_w^2}{d\ln Q^2}=
\frac{\sum_{ij}w_i\{(P^{(T)}_{ji}\otimes M_j)(z)-R_w^2(z)(P^{(T)}_{ji}\otimes B_j)(z)\}}{D_w(z)}. \tag{16}
$$

This is the quotient rule, not an unconditional numerical prediction. A signed moment need not be a squared geometric radius. Running flavor weights or higher-order hard coefficients must be differentiated as well. Varying $Q$ here differs from varying $\mu$ at fixed $Q$ in (14).

## 8. Scope of the result

Equations (6), (9) and (13) isolate the missing dynamical information. A QCD application needs a gauge-invariant matching calculation supplying (3) or its subtracted counterpart, uniform spectator and time-projection estimates such as (4), and an independent test of (14). A rate for a diagonal approximation must control the actual wave-weighted spatial error. Spin correlations, identical-particle symmetrization, coupled channels, electromagnetic final-state interactions, bound-state continuation, chiral-odd observables and energy correlations require separate analyses. The old extensions are not consequences of these theorems.
