#!/usr/bin/env python3
"""
Symbolic and numerical verification suite for:
  03_rg_evolution_observables.md
  (Theorem 2, Resolution Criterion 3, and Section 5 Sanity Checks & Corollaries)

Verifies:
  Suite 1: d=4-2*eps 1-loop splitting kinematics, Z_{ij} vs P_{ji}^{(T)} index order,
           factor of 2 in mu d/dmu vs d/d ln(mu^2), and momentum conservation sum rules.
  Suite 2: Koonin-Pratt integral operator K non-injectivity & ill-conditioning;
           exact operator-level RG equation for S_{12}^{h1h2/i}(r*; z, mu).
  Suite 3: Inhomogeneous 1->2 splitting UV finiteness at fixed R_T, large-|k*| |k*|^{-3}
           tail, exact collinear DiFF inhomogeneous log recovery, and |r*|->0 scaling.
  Suite 4: Theorem 2 observable source S_{12}(r*; z_h, Q): unit normalization,
           adjoint DGLAP equation for H_i, and exact all-orders & NLO RG invariance.
  Suite 5: Check 1 — Lednicky-Lyuboshitz formula, optical theorem, Bethe effective-range
           identity, and exact numerical benchmark against a finite-range square well.
  Suite 6: Check 2 — PRL prediction for d R_eff^2(z_h, Q) / d ln(Q^2): exact endpoint
           cancellation, flavor-sum collapse, and numerical DGLAP evolution verification.
  Suite 7: Corollaries 5.1-5.3 — Near-side EEC perturbative matching, chiral-odd H_1^angle
           Watson phase & transversity evolution, and shallow bound-state coalescence B_2.
"""

import math
import mpmath as mp
import numpy as np
import scipy.integrate as integrate
import scipy.special as special
import sympy as sp

PASS_COUNT = 0
FAIL_COUNT = 0


def check(name: str, condition: bool, detail: str = ""):
    global PASS_COUNT, FAIL_COUNT
    if condition:
        PASS_COUNT += 1
        print(f"  [PASS] {name}" + (f" ({detail})" if detail else ""))
    else:
        FAIL_COUNT += 1
        print(f"  [FAIL] {name}" + (f" ({detail})" if detail else ""))
        raise AssertionError(f"Check failed: {name} -- {detail}")


# =============================================================================
# SUITE 1: 1-loop d=4-2*eps splitting, Z_{ij} vs P_{ji}^{(T)}, momentum sum rule
# =============================================================================
def suite_1_dglap_renormalization():
    print("\n=== SUITE 1: 1-Loop d=4-2*eps Renormalization & Timelike DGLAP ===")
    y, eps, z, u = sp.symbols("y eps z u", positive=True)
    d = 4 - 2 * eps
    CF, CA, TR, Nf = sp.symbols("C_F C_A T_R N_f", positive=True)
    alpha_s, mu = sp.symbols("alpha_s mu", positive=True)

    # 1a. Exact d-dimensional transverse Jacobian & z^{d-3} cancellation + FF light-ray rescaling Eq. (1.19)
    # z = y * u, d^{d-2} k_T = y^{-(d-2)} d^{d-2} q_T => z^{d-3} * y^{-(d-2)} = (1/y) * u^{d-3}
    ratio = sp.simplify((y * u) ** (d - 3) * y ** (-(d - 2)) / (u ** (d - 3) / y))
    check("1a(i). Exact z^{d-3} * y^{-(d-2)} = u^{d-3}/y for all d=4-2*eps", ratio == 1)
    # Coordinate-space FF light-ray rescaling xi^-_tilde = xi^-/y (d xi^- = y d xi^-_tilde):
    # O_{q,B}(xi^-) = int dy/y^{d-1} Z O_{q,R}(xi^-/y) => z^{d-3} * y^{-(d-1)} * y = u^{d-3}/y
    # Bare gluon G^{+a}G^{+b} with z^{d-2}: dy/y^d => z^{d-2} * y^{-d} * y = u^{d-2}/y
    ratio_lr_q = sp.simplify((y * u) ** (d - 3) * y ** (-(d - 1)) * y / (u ** (d - 3) / y))
    ratio_lr_g = sp.simplify((y * u) ** (d - 2) * y ** (-d) * y / (u ** (d - 2) / y))
    check(
        "1a(ii). FF coordinate-space light-ray rescaling Eq. (1.19): dy/y^{d-1} (quark/k^+-norm gluon) & dy/y^d (bare gluon)",
        ratio_lr_q == 1 and ratio_lr_g == 1,
    )

    # 1b. Exact d-dimensional light-cone gauge Dirac trace T / (8 k^+ k^2)
    # T = k^+ k^2 [4(d-2)(1-y) + 16 y/(1-y)]
    T_over_8kk2 = sp.simplify((4 * (d - 2) * (1 - y) + 16 * y / (1 - y)) / 8)
    expected_Pqq_d = (1 + y**2) / (1 - y) - eps * (1 - y)
    check(
        "1b(i). d-dim q->qg splitting numerator = (1+y^2)/(1-y) - eps*(1-y)",
        sp.simplify(T_over_8kk2 - expected_Pqq_d) == 0,
    )

    # 1b(ii). Non-tautological 4x4 explicit Dirac gamma-matrix trace verification of Eq. (4.5) at d=4
    I2 = np.eye(2)
    sx = np.array([[0, 1], [1, 0]], dtype=complex)
    sy = np.array([[0, -1j], [1j, 0]], dtype=complex)
    sz = np.diag([1.0, -1.0]).astype(complex)
    g0 = np.block([[I2, 0 * I2], [0 * I2, -I2]]).astype(complex)
    G_mat = [g0] + [np.block([[0 * I2, s], [-s, 0 * I2]]).astype(complex) for s in (sx, sy, sz)]
    eta_m = np.diag([1.0, -1.0, -1.0, -1.0])
    slash = lambda p: sum(eta_m[m, m] * p[m] * G_mat[m] for m in range(4))
    mdot = lambda a, b: float(a @ eta_m @ b)
    lc_vec = lambda plus, minus, t: np.array([(plus + minus) / np.sqrt(2.0), t[0], t[1], (plus - minus) / np.sqrt(2.0)])
    n_vec = lc_vec(0.0, 1.0, (0.0, 0.0))
    rng = np.random.default_rng(42)
    max_trace_err = 0.0
    for _ in range(8):
        kp = float(rng.uniform(0.8, 5.0))
        yv = float(rng.uniform(0.05, 0.95))
        lT = rng.normal(0.0, 1.2, 2)
        l_vec = lc_vec(yv * kp, float(lT @ lT) / (2.0 * yv * kp), lT)
        pg_vec = lc_vec((1.0 - yv) * kp, float(lT @ lT) / (2.0 * (1.0 - yv) * kp), -lT)
        k_vec = l_vec + pg_vec
        k2 = mdot(k_vec, k_vec)
        npg = mdot(n_vec, pg_vec)
        T_explicit = 0.0j
        sl_n, sl_k, sl_l = slash(n_vec), slash(k_vec), slash(l_vec)
        for mu in range(4):
            for nu in range(4):
                d_mn = -eta_m[mu, nu] + (
                    eta_m[mu, mu] * pg_vec[mu] * eta_m[nu, nu] * n_vec[nu]
                    + eta_m[mu, mu] * n_vec[mu] * eta_m[nu, nu] * pg_vec[nu]
                ) / npg
                if d_mn != 0.0:
                    T_explicit += d_mn * np.trace(sl_n @ sl_k @ G_mat[mu] @ sl_l @ G_mat[nu] @ sl_k)
        T_pred = 8.0 * kp * k2 * (1.0 + yv**2) / (1.0 - yv)
        max_trace_err = max(max_trace_err, abs(T_explicit - T_pred) / abs(T_pred))
    check(
        "1b(ii). Explicit 4x4 gamma-matrix Dirac trace Eq. (4.5) at d=4: T = 8 k^+ k^2 (1+y^2)/(1-y)",
        max_trace_err < 1e-12,
        f"max rel err = {max_trace_err:.2e} across 8 random kinematics",
    )

    # 1c. Exact LO momentum conservation sum rules: sum_j int_0^1 dy y P_{ji}^{(0)}(y) = 0
    # Regularized LO splitting functions:
    # P_{qq}^{(0)}(y) = C_F [ (1+y^2)/(1-y)_+ + (3/2) delta(1-y) ]
    # P_{gq}^{(0)}(y) = C_F [ (1+(1-y)^2)/y ]
    # P_{qg}^{(0)}(y) = T_R [ y^2 + (1-y)^2 ]  (per single quark or antiquark flavor!)
    # P_{gg}^{(0)}(y) = 2 C_A [ y/(1-y)_+ + (1-y)/y + y(1-y) ] + ((11 C_A - 4 N_f T_R)/6) delta(1-y)
    # Action of (f(y)/(1-y)_+) on test function g(y): int_0^1 dy (f(y)*g(y) - f(1)*g(1))/(1-y)
    # Wait: P_{qq}^{(0)}(y) = C_F [ (1+y^2)/(1-y)_+ + (3/2) delta(1-y) ]
    # Note standard definition: [g(y)/(1-y)]_+ acts on h(y) as int_0^1 dy g(y) [h(y)-h(1)]/(1-y)
    # Wait! Check BOTH conventions:
    #   Convention A: (1+y^2)/(1-y)_+ = (1+y^2) * (1/(1-y))_+  (plus only on 1/(1-y)):
    #     int_0^1 dy y (1+y^2)/(1-y)_+ = int_0^1 dy (y(1+y^2) - 2)/(1-y) = -17/6; + 3/2 = -4/3.
    #   Convention B: ((1+y^2)/(1-y))_+ (plus on whole fraction):
    #     int_0^1 dy y ((1+y^2)/(1-y))_+ = int_0^1 dy (y-1)(1+y^2)/(1-y) = -4/3 (NO +3/2 delta!).
    # Verify BOTH conventions agree identically!
    I_qq_convA = CF * (sp.integrate(sp.simplify((y * (1 + y**2) - 2) / (1 - y)), (y, 0, 1)) + sp.Rational(3, 2))
    I_qq_convB = CF * sp.integrate(sp.simplify((y - 1) * (1 + y**2) / (1 - y)), (y, 0, 1))
    check(
        "1c(i). Plus-distribution identity: (1+y^2)/(1-y)_+ + 3/2 delta(1-y) == ((1+y^2)/(1-y))_+",
        sp.simplify(I_qq_convA - I_qq_convB) == 0 and sp.simplify(I_qq_convA + sp.Rational(4, 3) * CF) == 0,
        f"int y P_qq^(0) = {I_qq_convA}",
    )

    I_gq = CF * sp.integrate(y * (1 + (1 - y) ** 2) / y, (y, 0, 1))
    check(
        "1c(ii). Quark momentum conservation: int_0^1 dy y [P_{qq}^{(0)} + P_{gq}^{(0)}] = 0",
        sp.simplify(I_qq_convA + I_gq) == 0,
        f"{I_qq_convA} + {I_gq} = 0",
    )

    # Gluon momentum conservation: 2*Nf flavors of q, qbar + g
    I_qg_single = TR * sp.integrate(y * (y**2 + (1 - y) ** 2), (y, 0, 1))
    beta0_half = (11 * CA - 4 * Nf * TR) / 6
    I_gg = (
        2 * CA * (
            sp.integrate(sp.simplify((y * y - 1) / (1 - y)), (y, 0, 1))
            + sp.integrate(y * (1 - y) / y, (y, 0, 1))
            + sp.integrate(y * y * (1 - y), (y, 0, 1))
        )
        + beta0_half
    )
    check(
        "1c(iii). Gluon momentum conservation: int_0^1 dy y [P_{gg}^{(0)} + 2 N_f P_{qg}^{(0)}] = 0",
        sp.simplify(I_gg + 2 * Nf * I_qg_single) == 0,
        f"I_gg={sp.simplify(I_gg)}, 2*Nf*I_qg={2*Nf*I_qg_single}",
    )

    # 1d. Matrix index order check in Mellin space for (q, qbar, g) singlet system
    # Bare-to-renormalized: D_{B,i} = sum_j Z_{ij} D_{R,j}  (vector notation: D_B = Z D_R)
    # 1-loop MSbar: Z_{ij} = delta_{ij} + (alpha_s / (2 pi eps)) * P_{ji}^{(0)}
    # i.e. Z = I + (alpha_s / (2 pi eps)) * (P^{(0)})^T
    # With mu d(alpha_s)/dmu = -2 eps alpha_s + O(alpha_s^2):
    # mu dZ/dmu = -(alpha_s / pi) * (P^{(0)})^T
    # From mu d(Z D_R)/dmu = 0 => mu dD_R/dmu = -Z^{-1} (mu dZ/dmu) D_R = +(alpha_s / pi) (P^{(0)})^T D_R
    # Component-wise: mu dD_{R,i}/dmu = (alpha_s / pi) sum_j (P^{(0)T})_{ij} D_{R,j} = (alpha_s / pi) sum_j P_{ji}^{(0)} D_{R,j}
    # And dD_{R,i}/d ln(mu^2) = (1/2) mu dD_{R,i}/dmu = (alpha_s / (2 pi)) sum_j P_{ji}^{(0)} D_{R,j}.
    Pqq, Pgq, Pqg, Pgg = sp.symbols("P_qq P_gq P_qg P_gg")
    # 3x3 basis: (q, qbar, g) for 1 flavor (generalizes trivially to 2*Nf + 1)
    # Standard splitting matrix M_{ji} = P_{j <- i}:
    # Row = daughter j, Col = parent i:
    P_mat = sp.Matrix([
        [Pqq, 0, Pqg],
        [0, Pqq, Pqg],
        [Pgq, Pgq, Pgg],
    ])
    I3 = sp.eye(3)
    # Z_{ij} = delta_{ij} + (alpha_s / (2 pi eps)) * P_{ji} => Z = I + (alpha_s/(2 pi eps)) * P_mat.T
    Z_mat = I3 + (alpha_s / (2 * sp.pi * eps)) * P_mat.T
    # Derivative using mu d(alpha_s)/dmu = -2 eps alpha_s:
    dZ_dlnmu = sp.diff(Z_mat, alpha_s) * (-2 * eps * alpha_s)
    # Leading-order Z^{-1} = I - (alpha_s / (2 pi eps)) P_mat.T + O(alpha_s^2)
    gamma_mat = (-Z_mat.inv() * dZ_dlnmu).applyfunc(
        lambda expr: sp.simplify(sp.series(expr, alpha_s, 0, 2).removeO())
    )
    # Expected: gamma_mat * D_R gives (alpha_s / pi) * [Pqq Dq + Pgq Dg, Pqq Dqbar + Pgq Dg, Pqg Dq + Pqg Dqbar + Pgg Dg]^T
    Dq, Dqb, Dg = sp.symbols("D_q D_qbar D_g")
    D_vec = sp.Matrix([Dq, Dqb, Dg])
    dD_dlnmu = sp.simplify(gamma_mat * D_vec)
    dD_dlnmu2 = sp.simplify(dD_dlnmu / 2)
    expected_dlnmu2 = (alpha_s / (2 * sp.pi)) * sp.Matrix([
        Pqq * Dq + Pgq * Dg,
        Pqq * Dqb + Pgq * Dg,
        Pqg * Dq + Pqg * Dqb + Pgg * Dg,
    ])
    check(
        "1d(i). Matrix transpose identity: Z_{ij} <-> P_{ji}^{(0)} yields exact dD_i/dln(mu^2) = sum_j P_{ji} D_j",
        sp.simplify(dD_dlnmu2 - expected_dlnmu2) == sp.zeros(3, 1),
    )
    check(
        "1d(ii). Exact factor of 2: mu dD/dmu = 2 * dD/dln(mu^2) = (alpha_s/pi) sum_j P_{ji}^{(0)} D_j",
        sp.simplify(dD_dlnmu - 2 * expected_dlnmu2) == sp.zeros(3, 1),
    )


# =============================================================================
# SUITE 2: Koonin-Pratt Operator K Non-Injectivity & Exact RG Equation for S_12
# =============================================================================
def suite_2_kp_operator_and_rg_closure():
    print("\n=== SUITE 2: Koonin-Pratt Operator Non-Injectivity & S_12 RG Closure ===")
    # 2a. Analytic kernel elements of K[f](k*) = int d^3r* |Psi_{k*}^{(-)}(r*)|^2 f(r*)
    r, R = sp.symbols("r R", positive=True)
    # (i) Distinguishable V_12 = 0: |Psi|^2 = 1. f(r) = (r^2/(6 R^2) - 1) * Gaussian(r) has int d^3r f = 0, ||f||_1 > 0
    gauss = sp.exp(-(r**2) / (4 * R**2)) / (4 * sp.pi * R**2) ** sp.Rational(3, 2)
    f_null_dist = (r**2 / (6 * R**2) - 1) * gauss
    int_f_dist = sp.simplify(4 * sp.pi * sp.integrate(r**2 * f_null_dist, (r, 0, sp.oo)))
    l1_norm_dist = float(4 * np.pi * integrate.quad(lambda rv: rv**2 * abs((rv**2 / 6.0 - 1.0) * np.exp(-rv**2 / 4.0) / (4 * np.pi) ** 1.5), 0, np.inf)[0])
    check(
        "2a(i). V_12=0 distinguishable: K[f_null] = 0 identically with ||f_null||_{L^1} > 0",
        int_f_dist == 0 and l1_norm_dist > 0.5,
        f"K[f]=0, ||f||_1={l1_norm_dist:.4f}",
    )

    # (ii) Identical bosons/fermions V_12 = 0: |Psi|^2 = 1 +/- cos(2 k*.r*) is strictly even in r*
    # Any odd function f(r*) = r_z* * gauss(r*) satisfies K[f](k*) = 0 for ALL k* in R^3!
    rz, kz = sp.symbols("r_z k_z", real=True)
    # 1D longitudinal integral int_{-oo}^{oo} dr_z r_z exp(-r_z^2/(4R^2)) [1 +/- cos(2 k_z r_z)] = 0
    int_odd = sp.integrate(rz * sp.exp(-(rz**2) / (4 * R**2)) * (1 + sp.cos(2 * kz * rz)), (rz, -sp.oo, sp.oo))
    check("2a(ii). V_12=0 identical: odd dipole f(r*)=r_z*G(r*) is in ker(K) for ALL k*", int_odd == 0)

    # (iii) Numerical SVD ill-conditioning of K on low-k* femtoscopic domain k* in [0, 0.2 GeV]
    # Use s-wave scattering wave function with a_0 = 5 fm, R_max = 10 fm
    # Note: double-precision SVD saturates above 1/eps_mach (~4.5e15), so compute true 60-digit mpmath SVD!
    hbarc = 0.1973269804  # GeV*fm
    a0_fm = 5.0

    def build_K_mat(n_grid):
        k_grid = np.linspace(0.005, 0.20, n_grid) / hbarc  # fm^{-1}
        r_grid = np.linspace(0.2, 10.0, n_grid)  # fm
        dr = r_grid[1] - r_grid[0]
        K_m = np.zeros((len(k_grid), len(r_grid)))
        for ik, kv in enumerate(k_grid):
            f0 = 1.0 / (-1.0 / a0_fm - 1j * kv)
            psi2 = (
                1.0
                + abs(f0) ** 2 / r_grid**2
                + np.real(f0) * np.sin(2 * kv * r_grid) / (kv * r_grid**2)
                - np.imag(f0) * (1.0 - np.cos(2 * kv * r_grid)) / (kv * r_grid**2)
            )
            K_m[ik, :] = 4 * np.pi * r_grid**2 * dr * psi2
        return K_m

    K_mat_40 = build_K_mat(40)
    svals_40 = np.linalg.svd(K_mat_40, compute_uv=False)
    cond_dp_40 = svals_40[0] / svals_40[-1]
    mp.mp.dps = 60
    sv_mp_40 = sorted([float(s) for s in mp.svd_r(mp.matrix(K_mat_40.tolist()), compute_uv=False)])
    cond_mp_40 = sv_mp_40[-1] / max(sv_mp_40[0], 1e-300)
    K_mat_80 = build_K_mat(80)
    sv_mp_80 = sorted([float(s) for s in mp.svd_r(mp.matrix(K_mat_80.tolist()), compute_uv=False)])
    cond_mp_80 = sv_mp_80[-1] / max(sv_mp_80[0], 1e-300)
    check(
        "2a(iii). Finite-k* Fredholm K matrix is exponentially ill-conditioned (60-digit mpmath SVD)",
        cond_mp_40 > 1e19 and cond_mp_80 > 1e21 and cond_mp_80 > cond_mp_40,
        f"dp n=40 saturated={cond_dp_40:.2e}; 60-digit mpmath: n=40 -> {cond_mp_40:.2e}, n=80 -> {cond_mp_80:.2e}",
    )

    # 2b. Verify nonlinear RG equation for S_{12}^{h1h2/i}(r*; z, mu) = F_i / D_{0,i}
    # Using discrete 2-flavor (q, g) + 2-point u-quadrature toy model to verify exact quotient rule & unit norm
    Dq_z, Dg_z, Dq_u, Dg_u = sp.symbols("D_qz D_gz D_qu D_gu", positive=True)
    Sq_z, Sg_z, Sq_u, Sg_u = sp.symbols("S_qz S_gz S_qu S_gu", real=True)
    Pqq_loc, Pqq_nonloc, Pgq_nonloc = sp.symbols("P_qq_loc P_qq_nl P_gq_nl", real=True)
    # Homogeneous DGLAP for F_q(z) = Dq_z * Sq_z and Dq_z:
    dFq = Pqq_loc * (Dq_z * Sq_z) + Pqq_nonloc * (Dq_u * Sq_u) + Pgq_nonloc * (Dg_u * Sg_u)
    dDq = Pqq_loc * Dq_z + Pqq_nonloc * Dq_u + Pgq_nonloc * Dg_u
    dSq_quotient = sp.simplify((dFq - Sq_z * dDq) / Dq_z)
    dSq_formula = sp.simplify(
        (Pqq_nonloc * Dq_u * (Sq_u - Sq_z) + Pgq_nonloc * Dg_u * (Sg_u - Sq_z)) / Dq_z
    )
    check(
        "2b(i). Exact quotient-rule RG eq for S_12^q: local/delta term P_{qq,loc} cancels identically",
        sp.simplify(dSq_quotient - dSq_formula) == 0 and not dSq_quotient.has(Pqq_loc),
    )
    # Check unit normalization preservation: replace S_i -> 1 in RHS
    norm_deriv = dSq_formula.subs({Sq_z: 1, Sq_u: 1, Sg_u: 1})
    check("2b(ii). Normalization preservation: d/dln(mu^2) [int d^3r* S_12^i] = 0 identically", norm_deriv == 0)
    # Check universal fixed point: S_q(u) = S_g(u) = S_q(z) => dS_q/dln(mu^2) = 0
    S_univ = sp.Symbol("S_univ")
    check(
        "2b(iii). Universal-source fixed point: S_j(u) = S_univ => dS_i/dln(mu^2) = 0",
        dSq_formula.subs({Sq_z: S_univ, Sq_u: S_univ, Sg_u: S_univ}) == 0,
    )


# =============================================================================
# SUITE 3: Inhomogeneous 1->2 Splitting, Large-|k*| Tail, and |r*| -> 0 Scaling
# =============================================================================
def suite_3_inhomogeneous_r_to_zero():
    print("\n=== SUITE 3: Inhomogeneous 1->2 Splitting & |r*| -> 0 Limit ===")
    z, zeta, w = sp.symbols("z zeta w", positive=True)
    RT, p1, p2 = sp.symbols("R_T p_1perp p_2perp", real=True)
    z1 = z * (1 + zeta) / 2
    z2 = z * (1 - zeta) / 2
    u1 = z1 / w
    u2 = z2 / (1 - w)

    # 3a. Exact splitting relative transverse momentum q_T = (1-w) l_{1T} - w l_{2T}
    l1T = (RT - p1) / u1
    l2T = (-RT - p2) / u2
    qT = sp.simplify((1 - w) * l1T - w * l2T)
    qT_expected = sp.simplify(
        4 * w * (1 - w) / (z * (1 - zeta**2)) * RT
        - w * (1 - w) / z1 * p1
        + w * (1 - w) / z2 * p2
    )
    check("3a. Exact 1->2 splitting q_T formula in terms of R_T, p_{1perp}, p_{2perp}", sp.simplify(qT - qT_expected) == 0)

    # 3b. Large-|k*| limit of Jacobian & sin^2(theta*) cancellation
    kstar, theta, M1, M2 = sp.symbols("kstar theta M_1 M_2", positive=True)
    E1 = sp.sqrt(M1**2 + kstar**2)
    E2 = sp.sqrt(M2**2 + kstar**2)
    Mh = E1 + E2
    kz = kstar * sp.cos(theta)
    zeta_k = 2 * kz / Mh + (M1**2 - M2**2) / Mh**2
    J_exact = sp.simplify((1 - zeta_k**2) * Mh / (2 * E1 * E2))
    # Leading large-k* asymptotic (set M1 = M2 = 0 for k* >> M1, M2):
    J_asym = sp.simplify(J_exact.subs({M1: 0, M2: 0}))
    check(
        "3b(i). Large-k* Jacobian limit: |d(zeta,R_T)/d^3k*| -> sin^2(theta*)/k*",
        sp.simplify(J_asym - sp.sin(theta) ** 2 / kstar) == 0,
    )
    # Product with 1/R_T^2 = 1/(k*^2 sin^2(theta*)):
    tail_factor = sp.simplify(J_asym / (kstar * sp.sin(theta)) ** 2)
    check(
        "3b(ii). Exact sin^2(theta*) cancellation: tilde{D}_1 ~ (alpha_s / (2 pi^2 |k*|^3)) * I_i(z, cos theta*)",
        sp.simplify(tail_factor - 1 / kstar**3) == 0,
    )

    # 3c. Exact recovery of collinear DiFF inhomogeneous log upon integrating over |k*| in [Lambda, mu]
    alpha_s, Lam, mu = sp.symbols("alpha_s Lambda mu", positive=True)
    # int_0^{2pi} dphi int_Lam^mu k*^2 dk* [alpha_s / (2 pi^2 k*^3)]
    log_coeff = sp.simplify(2 * sp.pi * sp.integrate(kstar**2 * alpha_s / (2 * sp.pi**2 * kstar**3), (kstar, Lam, mu)))
    expected_log = (alpha_s / (2 * sp.pi)) * sp.log(mu**2 / Lam**2)
    check(
        "3c. Integrating tilde{D}_1^{1->2} over d^3k* recovers exact (alpha_s/(2 pi)) ln(mu^2/Lambda^2) inhomogeneous term",
        sp.simplify(log_coeff - expected_log) == 0,
        f"coeff = {log_coeff}",
    )

    # 3d. Coordinate-space scaling at |r*| -> 0:
    # (i) 3D Fourier transform of |k*|^{-3/2} scales as |r*|^{-3/2} => W_i^{pert}(r*) = |tilde{A}(r*)|^2 ~ alpha_s/|r*|^3
    #     Check integral int_{1/mu}^{1/Lam} 4 pi r^2 dr / r^3 = 4 pi ln(mu/Lam) = 2 pi ln(mu^2/Lam^2)
    r_sym = sp.Symbol("r", positive=True)
    r3_int = sp.simplify(sp.integrate(4 * sp.pi * r_sym**2 / r_sym**3, (r_sym, 1 / mu, 1 / Lam)))
    check(
        "3d(i). k*-integrated W_i(r*) ~ 1/|r*|^3 produces exact logarithmic UV divergence at r* ~ 1/mu",
        sp.simplify(r3_int - 2 * sp.pi * sp.log(mu**2 / Lam**2)) == 0,
    )
    # (ii) Fixed k*=0 Wigner density F_i(r*) ~ ln(1/(r* Lam)) IS strictly L^1_loc(R^3):
    l1_log_check = sp.integrate(4 * sp.pi * r_sym**2 * (-sp.log(r_sym)), (r_sym, 0, 1))
    check(
        "3d(ii). Fixed-k*=0 logarithmic singularity ln(1/r*) is strictly L^1(R^3)-integrable",
        l1_log_check == sp.Rational(4, 9) * sp.pi,
        f"int_0^1 4 pi r^2 |ln r| dr = {l1_log_check}",
    )


# =============================================================================
# SUITE 4: Theorem 2 — Observable Source S_{12}(r*; z_h, Q) & RG Invariance
# =============================================================================
def suite_4_theorem2_observable_source():
    print("\n=== SUITE 4: Theorem 2 — Observable Source S_12 & RG Invariance ===")
    alpha_s, L = sp.symbols("alpha_s L", real=True)  # L = ln(Q^2 / mu^2)
    sigma0, eu2, ed2 = sp.symbols("sigma_0 e_u2 e_d2", positive=True)
    Pqq, Pgq, Pqg, Pgg = sp.symbols("P_qq P_gq P_qg P_gg")
    cq1, cg1 = sp.symbols("c_q1 c_g1")
    # Mellin-moment representation for Nf=2 (u, ubar, d, dbar, g) -> 5 channels
    # Hard coefficient row vector H^T = [H_u, H_ubar, H_d, H_dbar, H_g]
    a = alpha_s / (2 * sp.pi)
    sum_eq2 = eu2 + ed2  # sum_{q=1}^{Nf} e_q^2
    H_u = sigma0 * eu2 * (1 + a * (Pqq * L + cq1))
    H_d = sigma0 * ed2 * (1 + a * (Pqq * L + cq1))
    # Crucial factor of 2 in H_g = sigma0 * (2 sum_q e_q^2) * a * (Pgq * L + cg1)
    H_g = sigma0 * (2 * sum_eq2) * a * (Pgq * L + cg1)
    H_vec = sp.Matrix([H_u, H_u, H_d, H_d, H_g])

    # 5x5 timelike evolution matrix (P^{(0)})^T acting on F = [F_u, F_ubar, F_d, F_dbar, F_g]^T
    # dF_i / d ln(mu^2) = a * sum_j P_{ji}^{(0)} F_j = a * (P_T * F)_i
    P_T = sp.Matrix([
        [Pqq, 0, 0, 0, Pgq],
        [0, Pqq, 0, 0, Pgq],
        [0, 0, Pqq, 0, Pgq],
        [0, 0, 0, Pqq, Pgq],
        [Pqg, Pqg, Pqg, Pqg, Pgg],
    ])

    # 4a. Verify adjoint DGLAP equation dH_j/dln(mu^2) + sum_i H_i P_{ji} = O(alpha_s^2)
    # Note d/dln(mu^2) = -d/dL (since L = ln(Q^2/mu^2)) and d(alpha_s)/dln(mu^2) = O(alpha_s^2)
    dH_dlnmu2 = -sp.diff(H_vec, L)
    adjoint_residual = sp.Matrix([
        sp.series(val, alpha_s, 0, 2).removeO()
        for val in (dH_dlnmu2 + a * P_T.T * H_vec)
    ])
    check(
        "4a. Adjoint DGLAP equation dH_j/dln(mu^2) = -sum_i H_i P_{ji}^{(T)} holds at O(alpha_s)",
        adjoint_residual == sp.zeros(5, 1),
    )

    # 4b. Verify numerator N(r*), denominator D, and ratio S_12 = N/D are RG-invariant to O(alpha_s)
    Fu, Fub, Fd, Fdb, Fg = sp.symbols("F_u F_ub F_d F_db F_g")
    Du, Dub, Dd, Ddb, Dg = sp.symbols("D_u D_ub D_d D_db D_g", positive=True)
    F_vec = sp.Matrix([Fu, Fub, Fd, Fdb, Fg])
    D_vec = sp.Matrix([Du, Dub, Dd, Ddb, Dg])

    N_expr = (H_vec.T * F_vec)[0]
    D_expr = (H_vec.T * D_vec)[0]
    dF_dlnmu2 = a * P_T * F_vec
    dD_dlnmu2 = a * P_T * D_vec

    dN_dlnmu2 = (dH_dlnmu2.T * F_vec + H_vec.T * dF_dlnmu2)[0]
    dD_dlnmu2_tot = (dH_dlnmu2.T * D_vec + H_vec.T * dD_dlnmu2)[0]
    dS12_dlnmu2 = sp.series((dN_dlnmu2 * D_expr - N_expr * dD_dlnmu2_tot) / D_expr**2, alpha_s, 0, 2).removeO()

    check(
        "4b(i). Numerator N(r*) = sum_i H_i x F_i is mu-independent through O(alpha_s)",
        sp.series(dN_dlnmu2, alpha_s, 0, 2).removeO() == 0,
    )
    check(
        "4b(ii). Observable source S_12(r*; z_h, Q) = N/D is mu-independent through O(alpha_s)",
        sp.simplify(dS12_dlnmu2) == 0,
    )

    # 4c. Unit normalization check: replace F_i -> D_i (since int d^3r* S_12^i = 1) => N/D == 1 identically
    norm_ratio = sp.simplify(N_expr.subs({Fu: Du, Fub: Dub, Fd: Dd, Fdb: Ddb, Fg: Dg}) / D_expr)
    check("4c. Exact unit normalization int d^3r* S_12(r*; z_h, Q) = 1 identically", norm_ratio == 1)


# =============================================================================
# SUITE 5: Check 1 — Lednicky-Lyuboshitz, Optical Theorem & Square-Well Benchmark
# =============================================================================
def suite_5_lednicky_lyuboshitz():
    print("\n=== SUITE 5: Check 1 — Lednicky-Lyuboshitz & Exact Square-Well Benchmark ===")
    k, r, R, a0, r0 = sp.symbols("k r R a_0 r_0", positive=True)
    re_f, im_f, abs_f2 = sp.symbols("Re_f Im_f Abs_f2", real=True)

    # 5a. Exact symbolic evaluation of the three Gaussian source integrals
    S_gauss = sp.exp(-(r**2) / (4 * R**2)) / (4 * sp.pi * R**2) ** sp.Rational(3, 2)
    I_norm = sp.simplify(4 * sp.pi * sp.integrate(r**2 * S_gauss, (r, 0, sp.oo)))
    I_r2 = sp.simplify(4 * sp.pi * sp.integrate(r**2 * r**2 * S_gauss, (r, 0, sp.oo)))
    I_invr2 = sp.simplify(4 * sp.pi * sp.integrate(r**2 * (1 / r**2) * S_gauss, (r, 0, sp.oo)))
    I_im_term = sp.simplify(
        4 * sp.pi * sp.integrate(r**2 * (1 - sp.cos(2 * k * r)) / (k * r**2) * S_gauss, (r, 0, sp.oo))
    )
    check("5a(i). Gaussian source unit norm = 1", I_norm == 1)
    check("5a(ii). Gaussian mean square radius <r*^2> = 6 R^2", I_r2 == 6 * R**2)
    check("5a(iii). <1/r*^2> = 1/(2 R^2)", I_invr2 == 1 / (2 * R**2))
    check(
        "5a(iv). <(1-cos(2kr))/(k r^2)> = (1 - exp(-4 k^2 R^2))/(2 k R^2) = F_2(2kR)/R",
        sp.simplify(I_im_term - (1 - sp.exp(-4 * k**2 * R**2)) / (2 * k * R**2)) == 0,
    )

    # Verify Dawson/F_1 integral numerically to 1e-14 across k*R
    for kR_val in [0.1, 0.5, 1.0, 2.5]:
        R_val = 2.0
        k_val = kR_val / R_val
        num_I_re = integrate.quad(
            lambda rv: (1.0 / (2.0 * np.sqrt(np.pi) * R_val**3)) * np.exp(-(rv**2) / (4 * R_val**2)) * np.sin(2 * k_val * rv) / k_val,
            0.0,
            np.inf,
            epsabs=1e-14,
            epsrel=1e-14,
        )[0]
        x = 2.0 * k_val * R_val
        F1_val = special.dawsn(x) / x
        exact_re = 2.0 / (np.sqrt(np.pi) * R_val) * F1_val
        check(
            f"5a(v). <sin(2kr)/(k r^2)> = (2/(sqrt(pi) R)) F_1(2kR) at kR={kR_val}",
            abs(num_I_re - exact_re) < 1e-13,
            f"err={abs(num_I_re - exact_re):.2e}",
        )

    # 5b. Optical theorem & threshold analyticity (zero linear O(k) term in C_LL(k))
    f0_expr = 1 / (-1 / a0 + sp.Rational(1, 2) * r0 * k**2 - sp.I * k)
    im_f0 = sp.simplify(sp.im(f0_expr))
    k_abs_f0_sq = sp.simplify(k * f0_expr * sp.conjugate(f0_expr))
    check(
        "5b(i). Exact elastic optical theorem Im f_0(k) = k |f_0(k)|^2",
        sp.simplify(im_f0 - k_abs_f0_sq) == 0,
    )

    # Taylor expand C_LL(k) around k=0 up to O(k^2)
    x = 2 * k * R
    # F_1(x) = 1 - (2/3) x^2 + O(x^4), F_2(x) = x - (1/2) x^3 + O(x^5)
    F1_ser = 1 - sp.Rational(2, 3) * x**2
    F2_ser = x - sp.Rational(1, 2) * x**3
    re_f0_ser = sp.series(sp.re(f0_expr), k, 0, 3).removeO()
    im_f0_ser = sp.series(im_f0, k, 0, 3).removeO()
    abs2_f0_ser = sp.series(f0_expr * sp.conjugate(f0_expr), k, 0, 3).removeO()
    C_LL_ser = sp.expand(
        sp.series(
            1
            + abs2_f0_ser / (2 * R**2) * (1 - r0 / (2 * sp.sqrt(sp.pi) * R))
            + 2 * re_f0_ser / (sp.sqrt(sp.pi) * R) * F1_ser
            - im_f0_ser / R * F2_ser,
            k,
            0,
            3,
        ).removeO()
    )
    coeff_k1 = sp.simplify(sp.diff(C_LL_ser, k).subs(k, 0))
    C_LL_0 = sp.simplify(C_LL_ser.subs(k, 0))
    expected_C0 = 1 - 2 * a0 / (sp.sqrt(sp.pi) * R) + a0**2 / (2 * R**2) * (1 - r0 / (2 * sp.sqrt(sp.pi) * R))
    check("5b(ii). Zero linear O(k*) slope at threshold: dC_LL/dk*|_{k*=0} = 0", coeff_k1 == 0)
    check("5b(iii). Exact threshold value C_LL(0)", sp.simplify(C_LL_0 - expected_C0) == 0)

    # 5c. EXACT NUMERICAL BENCHMARK against an attractive 3D spherical square well!
    # V(r) = -V_0 for r < b, 0 for r > b. Let kappa_0^2 = 2 mu V_0.
    # For r < b: chi(r) = A sin(K r), K = sqrt(k^2 + kappa_0^2).
    # For r > b: chi_asym(r) = sin(k r + delta_0) / sin(delta_0).
    # Continuity at r = b fixes delta_0 and A = sin(k b + delta_0) / (sin(delta_0) sin(K b)).
    # Exact scattering length & effective range for a square well:
    #   a_0 = b * (1 - tan(kappa_0 b) / (kappa_0 b))
    #   r_0 = b * (1 - 1/(kappa_0^2 b^2) * ...): let's compute r_0 directly from Bethe's integral AND d(k cot delta)/d(k^2)!
    b = 0.8  # fm (short range)
    kappa0 = 1.6  # fm^{-1} (kappa0 * b = 1.28 < pi/2 -> no bound state, strong attraction!)
    # Exact zero-energy scattering length:
    a0_sw = b * (1.0 - np.tan(kappa0 * b) / (kappa0 * b))
    # Exact k cot delta_0(k):
    def k_cot_delta(kv):
        Kv = np.sqrt(kv**2 + kappa0**2)
        # Matching logarithmic derivative at r=b: K cot(K b) = k cot(k b + delta_0)
        # => tan(k b + delta_0) = (k/K) tan(K b) => delta_0 = arctan((k/K) tan(K b)) - k b
        # Wait: keep exact branch!
        t = (kv / Kv) * np.tan(Kv * b)
        delta0 = np.arctan(t) - kv * b
        return kv / np.tan(delta0), delta0

    # Compute exact effective range r_0 = 2 * d(k cot delta_0)/d(k^2) at k -> 0 analytically via SymPy!
    ksym, bsym, kap = sp.symbols("k_sw b_sw kap_sw", positive=True)
    Ksym = sp.sqrt(ksym**2 + kap**2)
    # K cot(K b) = k cot(k b + delta_0) => k cot(delta_0) = k * (K cot(K b) + k tan(k b)) / (k - K cot(K b) tan(k b))
    # Let's expand k cot(delta_0) in Taylor series in k around k=0 up to k^2:
    # From tan(k b + delta_0) = (k/K) tan(K b) => cot(delta_0) = (1 + (k/K) tan(K b) tan(k b)) / ((k/K) tan(K b) - tan(k b))
    kcd_sym = ksym * (1 + (ksym / Ksym) * sp.tan(Ksym * bsym) * sp.tan(ksym * bsym)) / (
        (ksym / Ksym) * sp.tan(Ksym * bsym) - sp.tan(ksym * bsym)
    )
    kcd_series = sp.series(kcd_sym, ksym, 0, 3).removeO()
    r0_sw_sym = sp.simplify(2 * sp.diff(kcd_series, ksym, 2) / 2)
    r0_sw_exact = float(r0_sw_sym.subs({bsym: b, kap: kappa0}))

    # Also verify Bethe's integral int_0^b [chi_asym(r)^2 - chi(r)^2] dr = r_0 / 2 at k -> 0!
    # At k -> 0: chi_asym(r) = 1 - r / a_0; chi(r) = ((1 - b/a_0) / sin(kappa0 b)) * sin(kappa0 r) for r < b
    A0 = (1.0 - b / a0_sw) / np.sin(kappa0 * b)
    bethe_int = integrate.quad(
        lambda rv: (1.0 - rv / a0_sw) ** 2 - (A0 * np.sin(kappa0 * rv)) ** 2,
        0.0,
        b,
        epsabs=1e-14,
        epsrel=1e-14,
    )[0]
    r0_sw_deriv = r0_sw_exact
    check(
        "5c(i). Bethe's Wronskian identity verified on 3D square well: int_0^b (chi_asym^2 - chi^2) dr == r_0/2",
        abs(bethe_int - 0.5 * r0_sw_exact) < 1e-13,
        f"Bethe={bethe_int:.12f}, r_0/2={0.5*r0_sw_exact:.12f}, a_0={a0_sw:.4f} fm, r_0={r0_sw_exact:.4f} fm",
    )

    # Now compare C_exact(k) - C_asym(k) vs Lednicky-Lyuboshitz effective-range correction
    # Delta C_LL = -(|f_0(k)|^2 / (2 R^2)) * (r_0 / (2 sqrt(pi) R)) at large R/b = 10, 20!
    kv_test = 0.08  # fm^{-1} (low k* << 1/b)
    kcd_val, delta0_val = k_cot_delta(kv_test)
    f0_val = 1.0 / (kcd_val - 1j * kv_test)
    Kv_test = np.sqrt(kv_test**2 + kappa0**2)
    A_k = np.sin(kv_test * b + delta0_val) / (np.sin(delta0_val) * np.sin(Kv_test * b))

    for R_fm in [8.0, 20.0]:
        def delta_psi2(rv):
            chi_ex = A_k * np.sin(Kv_test * rv)
            chi_as = np.sin(kv_test * rv + delta0_val) / np.sin(delta0_val)
            S_val = np.exp(-(rv**2) / (4 * R_fm**2)) / (4 * np.pi * R_fm**2) ** 1.5
            return 4 * np.pi * S_val * abs(f0_val) ** 2 * (chi_ex**2 - chi_as**2)

        dC_exact = integrate.quad(delta_psi2, 0.0, b, epsabs=1e-14)[0]
        dC_LL = -(abs(f0_val) ** 2 / (2 * R_fm**2)) * (r0_sw_deriv / (2 * np.sqrt(np.pi) * R_fm))
        rel_err = abs(dC_exact - dC_LL) / abs(dC_LL)
        # Expected error scales as O((b/R)^2) ~ O(r_0^2/R^2)
        check(
            f"5c(ii). Square-well exact inner correction matches LL -r_0/(2 sqrt(pi) R) at R={R_fm} fm",
            rel_err < 3.0 * (b / R_fm) ** 2 + 1e-3,
            f"dC_exact={dC_exact:.6e}, dC_LL={dC_LL:.6e}, rel_err={rel_err:.4e} ~ O((b/R)^2={(b/R_fm)**2:.2e})",
        )


# =============================================================================
# SUITE 6: Check 2 — PRL Prediction for d R_eff^2(z_h, Q) / d ln(Q^2)
# =============================================================================
def suite_6_radius_scaling_violation():
    print("\n=== SUITE 6: Check 2 — PRL Prediction for d R_eff^2(z_h, Q) / d ln(Q^2) ===")
    # 6a. Symbolic verification of endpoint cancellation & flavor-sum collapse
    z, y = sp.symbols("z y", positive=True)
    CF = sp.Rational(4, 3)
    # Test with smooth analytic functions:
    # D_q(u) = (1 - u)^2 / u,  R_eff^2(u) = R0^2 + c1 * (1 - u) + c2 * (1 - u)^2
    R0sq, c1, c2 = sp.symbols("R0sq c1 c2", real=True)
    Dbar = lambda u: (1 - u) ** 2 / u
    Reff2 = lambda u: R0sq + c1 * (1 - u) + c2 * (1 - u) ** 2

    # Compute P_{qq}^{(0)} convolution on N_q(z) = Dbar(z)*Reff2(z) and Dbar(z) SEPARATELY using exact plus-distribution:
    # (P_{qq}^{(0)} otimes f)(z) = C_F * [ int_z^1 dy/y ((1+y^2)/(1-y)) [f(z/y) - y*f(z)] + (3/2 + 2 ln(1-z)) f(z) ]
    # WAIT: Verify the exact plus-distribution formula on [z, 1] FIRST!
    # int_z^1 (dy/y) f(z/y) * [ (1+y^2)/(1-y)_+ + (3/2) delta(1-y) ]
    # Recall: int_z^1 dy g(y)/(1-y)_+ = int_z^1 dy [g(y) - g(1)]/(1-y) + g(1) ln(1-z).
    # Here g(y) = ((1+y^2)/y) * f(z/y), so g(1) = 2 * f(z).
    def conv_Pqq(f_func, z_val):
        integrand = ((1 + y**2) / y * f_func(z_val / y) - 2 * f_func(z_val)) / (1 - y)
        return CF * (sp.integrate(sp.simplify(integrand), (y, z_val, 1)) + (2 * sp.log(1 - z_val) + sp.Rational(3, 2)) * f_func(z_val))

    z_test = sp.Rational(1, 3)
    dN_q = conv_Pqq(lambda u: Dbar(u) * Reff2(u), z_test)
    dD_q = conv_Pqq(Dbar, z_test)
    quotient_q = sp.simplify((dN_q - Reff2(z_test) * dD_q) / Dbar(z_test))

    # Compare against our regular, delta-free, boundary-free master formula Term 1:
    # C_F * int_z^1 (du/u) ((1+(z/u)^2)/(1-z/u)) * (Dbar(u)/Dbar(z)) * [Reff2(u) - Reff2(z)]
    # Substitute u = z/y => du/u = dy/y:
    u_sym = sp.Symbol("u", positive=True)
    term1_integrand = CF * (1 + (z_test / u_sym) ** 2) / (u_sym * (1 - z_test / u_sym)) * (Dbar(u_sym) / Dbar(z_test)) * (Reff2(u_sym) - Reff2(z_test))
    term1_exact = sp.simplify(sp.integrate(sp.simplify(term1_integrand), (u_sym, z_test, 1)))
    check(
        "6a. Exact cancellation of delta(1-y) & ln(1-z) boundary term in quark z-drift Term 1",
        sp.simplify(quotient_q - term1_exact) == 0,
        f"diff = {sp.simplify(quotient_q - term1_exact)}",
    )

    # 6b. Full numerical DGLAP evolution check (coupled u, d, g system from Q_0=10.58 GeV to Q=91.2 GeV!)
    # Solve dD_i/dt = (alpha_s(t)/(2pi)) sum_j P_{ji}^{(0)} otimes D_j and SAME for M_i^{(2)} = D_i * R_i^2
    # where t = ln(Q^2)
    CF_v = 4.0 / 3.0
    CA_v = 3.0
    TR_v = 0.5
    Nf_v = 5
    beta0 = (11.0 * CA_v - 4.0 * Nf_v * TR_v) / 3.0  # 23/3 for Nf=5
    alpha_s_MZ = 0.1180
    MZ = 91.1876

    def alpha_s_run(Q_val):
        return alpha_s_MZ / (1.0 + alpha_s_MZ * beta0 / (4.0 * np.pi) * np.log((Q_val / MZ) ** 2))

    # Model at Q_0 = 10.58 GeV (Belle):
    # u-like (e_u^2 = 4/9, 2 active flavors u,c -> 4 channels with antiquarks)
    # d-like (e_d^2 = 1/9, 3 active flavors d,s,b -> 6 channels with antiquarks)
    # Gluon (1 channel), with R_g > R_q and mild z-dependence R_q^2(z) = Rq0^2 * (1 - 0.35 z)
    def Du0(zv):
        return 1.2 * zv ** (-1.1) * (1.0 - zv) ** 2.2

    def Dd0(zv):
        return 0.9 * zv ** (-1.1) * (1.0 - zv) ** 2.5

    def Dg0(zv):
        return 2.5 * zv ** (-1.3) * (1.0 - zv) ** 3.2

    def Ru2_0(zv):
        return (0.95**2) * (1.0 - 0.30 * zv)  # fm^2

    def Rd2_0(zv):
        return (1.02**2) * (1.0 - 0.25 * zv)  # fm^2

    def Rg2_0(zv):
        return (1.45**2) * (1.0 - 0.20 * zv)  # fm^2  (wider gluon source: C_A vs C_F!)

    # High-precision Gauss-Legendre integration for LO DGLAP RHS at arbitrary z
    def dglap_rhs(z_val, f_u, f_d, f_g, Q_val):
        # Returns (df_u/dt, df_d/dt, df_g/dt) where t = ln Q^2
        a = alpha_s_run(Q_val) / (2.0 * np.pi)
        # Transform y in [z_val, 1] via Gauss-Legendre
        nodes, weights = np.polynomial.legendre.leggauss(64)
        # Map [-1, 1] -> [z_val, 1]
        y_pts = 0.5 * (1.0 - z_val) * nodes + 0.5 * (1.0 + z_val)
        w_pts = 0.5 * (1.0 - z_val) * weights
        u_pts = z_val / y_pts

        fu_z, fd_z, fg_z = f_u(z_val), f_d(z_val), f_g(z_val)
        fu_u, fd_u, fg_u = f_u(u_pts), f_d(u_pts), f_g(u_pts)

        # P_{qq} otimes f_q:
        pqq_u = CF_v * (
            np.sum(w_pts * (((1.0 + y_pts**2) / y_pts) * fu_u - 2.0 * fu_z) / (1.0 - y_pts))
            + (1.5 + 2.0 * np.log(1.0 - z_val)) * fu_z
        )
        pqq_d = CF_v * (
            np.sum(w_pts * (((1.0 + y_pts**2) / y_pts) * fd_u - 2.0 * fd_z) / (1.0 - y_pts))
            + (1.5 + 2.0 * np.log(1.0 - z_val)) * fd_z
        )
        # P_{gq} otimes f_g:
        pgq_g = CF_v * np.sum(w_pts * ((1.0 + (1.0 - y_pts) ** 2) / (y_pts**2)) * fg_u)

        # Gluon evolution (for completeness): 2 u-like flavors (4 channels) + 3 d-like flavors (6 channels)
        pq_sum = 4.0 * fu_u + 6.0 * fd_u
        pqg_q = TR_v * np.sum(w_pts * ((y_pts**2 + (1.0 - y_pts) ** 2) / y_pts) * pq_sum)
        pgg_g = (
            2.0
            * CA_v
            * (
                np.sum(w_pts * (fg_u - fg_z) / (1.0 - y_pts))
                + np.log(1.0 - z_val) * fg_z
                + np.sum(w_pts * ((1.0 - y_pts) / y_pts**2 + (1.0 - y_pts)) * fg_u)
            )
            + (beta0 / 2.0) * fg_z
        )
        return a * (pqq_u + pgq_g), a * (pqq_d + pgq_g), a * (pqg_q + pgg_g)

    # Compare direct numerical derivative d(N/D)/dt vs our exact two-term PRL formula!
    Q0 = 10.58  # GeV
    eu2_v = 4.0 / 9.0
    ed2_v = 1.0 / 9.0
    # 2 u-like flavors (u,c) + antiquarks -> weight 4 * eu2_v; 3 d-like (d,s,b) + antiquarks -> weight 6 * ed2_v
    W_tot_charge = 4.0 * eu2_v + 6.0 * ed2_v  # = 2 * sum_{q=1}^5 e_q^2 = 22/9

    def Dbar_fn(zv):
        return (4.0 * eu2_v * Du0(zv) + 6.0 * ed2_v * Dd0(zv)) / W_tot_charge

    def Reff2_fn(zv):
        num = 4.0 * eu2_v * Du0(zv) * Ru2_0(zv) + 6.0 * ed2_v * Dd0(zv) * Rd2_0(zv)
        den = 4.0 * eu2_v * Du0(zv) + 6.0 * ed2_v * Dd0(zv)
        return num / den

    for z_val in [0.15, 0.30, 0.50, 0.75]:
        dDu, dDd, _ = dglap_rhs(z_val, Du0, Dd0, Dg0, Q0)
        dMu, dMd, _ = dglap_rhs(
            z_val,
            lambda zv: Du0(zv) * Ru2_0(zv),
            lambda zv: Dd0(zv) * Rd2_0(zv),
            lambda zv: Dg0(zv) * Rg2_0(zv),
            Q0,
        )
        D_val = 4.0 * eu2_v * Du0(z_val) + 6.0 * ed2_v * Dd0(z_val)
        N_val = 4.0 * eu2_v * Du0(z_val) * Ru2_0(z_val) + 6.0 * ed2_v * Dd0(z_val) * Rd2_0(z_val)
        dD_val = 4.0 * eu2_v * dDu + 6.0 * ed2_v * dDd
        dN_val = 4.0 * eu2_v * dMu + 6.0 * ed2_v * dMd
        dReff2_direct = (dN_val - (N_val / D_val) * dD_val) / D_val

        # Now compute using our EXACT TWO-TERM PRL MASTER FORMULA:
        nodes, weights = np.polynomial.legendre.leggauss(64)
        u_pts = 0.5 * (1.0 - z_val) * nodes + 0.5 * (1.0 + z_val)
        w_pts = 0.5 * (1.0 - z_val) * weights
        y_pts = z_val / u_pts
        a = alpha_s_run(Q0) / (2.0 * np.pi)

        term1 = a * CF_v * np.sum(
            w_pts
            * ((1.0 + y_pts**2) / (u_pts * (1.0 - y_pts)))
            * (Dbar_fn(u_pts) / Dbar_fn(z_val))
            * (Reff2_fn(u_pts) - Reff2_fn(z_val))
        )
        term2 = a * CF_v * np.sum(
            w_pts
            * ((1.0 + (1.0 - y_pts) ** 2) / (u_pts * y_pts))
            * (Dg0(u_pts) / Dbar_fn(z_val))
            * (Rg2_0(u_pts) - Reff2_fn(z_val))
        )
        dReff2_prl = term1 + term2
        rel_err = abs(dReff2_direct - dReff2_prl) / max(abs(dReff2_direct), 1e-12)
        check(
            f"6b. Exact match of PRL master formula at z={z_val:.2f} (Q=10.58 GeV)",
            rel_err < 1e-10,
            f"direct={dReff2_direct:+.6f}, PRL={dReff2_prl:+.6f} [T1={term1:+.5f}, T2={term2:+.5f}] fm^2, rel_err={rel_err:.2e}",
        )


# =============================================================================
# SUITE 7: Corollaries 5.1 (EEC), 5.2 (H_1^angle), 5.3 (Bound-State Coalescence)
# =============================================================================
def suite_7_corollaries():
    print("\n=== SUITE 7: Corollaries 5.1 (EEC), 5.2 (H_1^angle), 5.3 (Coalescence) ===")
    w, CF, CA, TR, Nf, alpha_s, chi, theta = sp.symbols("w C_F C_A T_R N_f alpha_s chi theta", positive=True)

    # 7a. Corollary 5.1: Perturbative EEC matching from 1->2 DiFF tail
    # Phat_{q -> qg}(w) = C_F (1 + w^2)/(1 - w)
    # Single-jet EEC jet function dJ_q/dchi = (alpha_s / (2 pi chi)) * 2 * int_0^1 dw w(1-w) Phat_{q->qg}(w)
    # (factor of 2 for the two ordered channels (q,g) and (g,q))
    I_q_qg = sp.integrate(w * (1 - w) * CF * (1 + w**2) / (1 - w), (w, 0, 1))
    dJq_dchi = sp.simplify((alpha_s / (2 * sp.pi * chi)) * 2 * I_q_qg)
    # e+e- near-side EEC: 2 jets * (E_1 E_2 / Q^2 = (1/4) z_1 z_2) = (1/2) dJ_q/dchi
    dSig_ee_dchi = sp.simplify(sp.Rational(1, 2) * dJq_dchi)
    # Convert chi = theta^2 / 4 => dchi/chi = 2 dtheta/theta:
    dSig_ee_dtheta = sp.simplify(dSig_ee_dchi.subs(chi, theta**2 / 4) * (theta / 2))
    check(
        "7a(i). Single-jet quark EEC jet function dJ_q/dchi = 3 C_F alpha_s / (4 pi chi)",
        sp.simplify(dJq_dchi - 3 * CF * alpha_s / (4 * sp.pi * chi)) == 0,
    )
    check(
        "7a(ii). e+e- near-side EEC dSigma/dchi = 3 C_F alpha_s / (8 pi chi) and dSigma/dtheta = 3 C_F alpha_s / (4 pi theta)",
        sp.simplify(dSig_ee_dchi - 3 * CF * alpha_s / (8 * sp.pi * chi)) == 0
        and sp.simplify(dSig_ee_dtheta - 3 * CF * alpha_s / (4 * sp.pi * theta)) == 0,
    )
    # Gluon jet EEC coefficient:
    # g -> gg: (1/2 identical symmetry * 2 ordered pairs = 1) * int_0^1 dw w(1-w) * 2 C_A [w/(1-w)+(1-w)/w+w(1-w)]
    I_g_gg = sp.integrate(w * (1 - w) * 2 * CA * (w / (1 - w) + (1 - w) / w + w * (1 - w)), (w, 0, 1))
    # g -> q qbar: Nf flavors * 2 ordered pairs (q,qbar)+(qbar,q) * int_0^1 dw w(1-w) * T_R [w^2+(1-w)^2]
    I_g_qq = 2 * Nf * sp.integrate(w * (1 - w) * TR * (w**2 + (1 - w) ** 2), (w, 0, 1))
    dJg_dchi = sp.simplify((alpha_s / (2 * sp.pi * chi)) * (I_g_gg + I_g_qq))
    check(
        "7a(iii). Gluon-jet EEC jet function dJ_g/dchi = (alpha_s/(2 pi chi)) * (7/5 C_A + 1/5 N_f T_R)",
        sp.simplify(I_g_gg - sp.Rational(7, 5) * CA) == 0
        and sp.simplify(I_g_qq - sp.Rational(1, 5) * Nf * TR) == 0,
        f"dJ_g/dchi = {dJg_dchi}",
    )

    # 7b. Corollary 5.2: Chiral-odd interference DiFF H_1^angle — Watson's theorem & transversity splitting
    d0, d1, R0, R1 = sp.symbols("delta_0 delta_1 R_0 R_1", real=True)
    # s-p interference term in Im[ (e^{-i d0} R_0)^* * (i e^{-i d1} R_1) ] vs Re[...]
    # Notice: in Psi_{k*}^{(-)}(r*) = e^{-i d0} R_0 + 3 i e^{-i d1} R_1 cos(theta) + ...
    # Interference in |Psi^{(-)}|^2 is 2 Re[ (e^{-i d0} R_0)^* (3 i e^{-i d1} R_1) ] = 6 R_0 R_1 Re[i e^{i(d0-d1)}]
    # = 6 R_0 R_1 sin(d1 - d0)!!
    sp_interf = sp.simplify(2 * sp.re(sp.conjugate(sp.exp(-sp.I * d0) * R0) * (3 * sp.I * sp.exp(-sp.I * d1) * R1)))
    check(
        "7b(i). Exact Watson phase in s-p interference of |Psi_{k*}^{(-)}|^2: 6 R_0 R_1 sin(delta_1 - delta_0)",
        sp.simplify(sp_interf - 6 * R0 * R1 * sp.sin(d1 - d0)) == 0,
    )
    # Exact 3D spherical average for l=1 transverse-spin dipole (S_T x hat{r}^*)_z (hat{k}^* . hat{r}^*):
    th_r, ph_r = sp.symbols("theta_r phi_r", real=True)
    Sx, Sy, khx, khy, khz = sp.symbols("S_x S_y khat_x khat_y khat_z", real=True)
    rhx = sp.sin(th_r) * sp.cos(ph_r)
    rhy = sp.sin(th_r) * sp.sin(ph_r)
    rhz = sp.cos(th_r)
    ST_cross_r_z = Sx * rhy - Sy * rhx
    khat_dot_rhat = khx * rhx + khy * rhy + khz * rhz
    ang_avg_3d = sp.simplify(
        sp.integrate(
            sp.integrate(ST_cross_r_z * khat_dot_rhat * sp.sin(th_r), (ph_r, 0, 2 * sp.pi)),
            (th_r, 0, sp.pi),
        )
        / (4 * sp.pi)
    )
    expected_avg_3d = sp.Rational(1, 3) * (Sx * khy - Sy * khx)
    check(
        "7b(i-b). Exact 3D l=1 dipole angular average: < (S_T x hat{r}^*)_z (hat{k}^*.hat{r}^*) > = (1/3)(S_T x hat{k}^*)_z",
        sp.simplify(ang_avg_3d - expected_avg_3d) == 0,
    )
    # Transversity LO splitting function delta P_{qq}^{(0)}(y) = C_F [2y/(1-y)_+ + (3/2) delta(1-y)]
    # Check 1st Mellin moment (tensor charge anomalous dimension): int_0^1 dy delta P_{qq}^{(0)}(y) = -1/2 C_F
    y = sp.Symbol("y", positive=True)
    mom1_trans = CF * (sp.integrate(sp.simplify((2 * y - 2) / (1 - y)), (y, 0, 1)) + sp.Rational(3, 2))
    check(
        "7b(ii). Transversity LO 1st moment int_0^1 dy delta P_{qq}^{(0)}(y) = -C_F / 2 (strictly negative -> tensor charge shrinks)",
        sp.simplify(mom1_trans + CF / 2) == 0,
    )

    # 7c. Corollary 5.3: Shallow bound-state pole residue & exact coalescence parameter B_2
    k, gamma_B, r0, R, d_B, M_p = sp.symbols("k gamma_B r_0 R d_B M_p", positive=True)
    # Effective-range pole condition: -1/a_0 = -gamma_B + (1/2) r_0 gamma_B^2
    inv_a0_pole = gamma_B - sp.Rational(1, 2) * r0 * gamma_B**2
    f0_pole = 1 / (-inv_a0_pole + sp.Rational(1, 2) * r0 * k**2 - sp.I * k)
    res_f0 = sp.simplify(sp.residue(f0_pole, k, sp.I * gamma_B))
    check(
        "7c(i). Exact bound-state pole residue: Res_{k=i*gamma_B} f_0(k) = i / (1 - gamma_B r_0)",
        sp.simplify(res_f0 - sp.I / (1 - gamma_B * r0)) == 0,
        f"Res = {res_f0}",
    )

    # Gaussian deuteron coalescence check:
    # D_1^{B/i}(z; mu) = (2 pi)^3 g_B tilde{D}_{1,(0)}^{pn/i}(z; mu) int d^3r* S_12(r*) |phi_B(r*)|^2
    # S_12(r*) = (4 pi R^2)^{-3/2} exp(-r^2/(4 R^2))
    # |phi_B(r*)|^2 = (pi d_B^2)^{-3/2} exp(-r^2/d_B^2)
    r = sp.Symbol("r", positive=True)
    S12_g = sp.exp(-(r**2) / (4 * R**2)) / (4 * sp.pi * R**2) ** sp.Rational(3, 2)
    phiB2_g = sp.exp(-(r**2) / (d_B**2)) / (sp.pi * d_B**2) ** sp.Rational(3, 2)
    overlap = sp.simplify(4 * sp.pi * sp.integrate(r**2 * S12_g * phiB2_g, (r, 0, sp.oo)))
    # Deuteron spin-isospin weight g_d = 3/4 (for pn -> d); relativistic factor 4 E_p E_n / (2 M_p) = 2 M_p?
    # Recall: E_d d^3N_d/d^3P_d = B_2 (E_p d^3N_p/d^3P_p)(E_n d^3N_n/d^3P_n)
    # With B_2 = (4 / (2 M_p)) * (2 pi)^3 * g_d * overlap = (2 / M_p) * (2 pi)^3 * (3/4) * overlap
    g_d = sp.Rational(3, 4)
    B2_derived = sp.simplify((2 / M_p) * (2 * sp.pi) ** 3 * g_d * overlap)
    B2_scheibl_heinz = 3 * sp.pi ** sp.Rational(3, 2) / (2 * M_p * (R**2 + d_B**2 / 4) ** sp.Rational(3, 2))
    check(
        "7c(ii). Exact Scheibl-Heinz / Blum-Takimoto deuteron coalescence B_2 = 3 pi^{3/2} / [2 M_p (R^2 + d^2/4)^{3/2}]",
        sp.simplify(B2_derived - B2_scheibl_heinz) == 0,
        f"B_2 = {B2_derived}",
    )


if __name__ == "__main__":
    suite_1_dglap_renormalization()
    suite_2_kp_operator_and_rg_closure()
    suite_3_inhomogeneous_r_to_zero()
    suite_4_theorem2_observable_source()
    suite_5_lednicky_lyuboshitz()
    suite_6_radius_scaling_violation()
    suite_7_corollaries()
    print(f"\nALL CHECKS COMPLETED: {PASS_COUNT} PASSED, {FAIL_COUNT} FAILED.")
