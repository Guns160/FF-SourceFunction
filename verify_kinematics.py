#!/usr/bin/env python3
"""
Symbolic and numerical verification of all kinematic, Lorentz-boost, phase-space,
operator-prefactor, and free-particle HBT identities for:
"Operator-Level Factorization Between the Femtoscopic Hadron-Hadron Source Function
and QCD Dihadron Fragmentation Functions" (01_literature_kinematics.md).
"""

import sympy as sp
import numpy as np


def banner(title: str) -> None:
    print("\n" + "=" * 78)
    print(f"CHECK: {title}")
    print("=" * 78)


def assert_zero_on_shell(expr, E1_sym, E2_sym, M1, M2, k2):
    """
    Exact symbolic proof that a rational expression in (E1*, E2*, kx, ky, kz, M1, M2)
    vanishes identically using ONLY E1*^2 = M1^2 + k*^2 and E2*^2 = M2^2 + k*^2.
    """
    num, den = sp.fraction(sp.together(expr))
    # Reduce all even powers of E1_sym and E2_sym via polynomial division mod (E1^2 - (M1^2+k2), E2^2 - (M2^2+k2))
    p = sp.Poly(sp.expand(num), E1_sym, E2_sym)
    rem = sp.Integer(0)
    for (a, b), coeff in p.terms():
        q1, r1 = divmod(a, 2)
        q2, r2 = divmod(b, 2)
        rem += coeff * (M1**2 + k2)**q1 * (M2**2 + k2)**q2 * E1_sym**r1 * E2_sym**r2
    assert sp.expand(rem) == 0, f"Non-zero remainder: {sp.expand(rem)}"


def check_1_dhf_and_prf_kinematics() -> None:
    banner("1. DHF Parametrization, M_h^2 Identity, Lorentz Boost & k_z* Mapping")

    M1, M2, Ph_p = sp.symbols("M1 M2 Ph_p", positive=True, real=True)
    zeta = sp.symbols("zeta", real=True)
    RTx, RTy = sp.symbols("RTx RTy", real=True)
    RT2 = RTx**2 + RTy**2

    # Metric diag(+, -, -, -)
    g = sp.diag(1, -1, -1, -1)

    # DHF light-cone components v^pm = (v^0 +- v^3)/sqrt(2)
    P1_p = (1 + zeta) / 2 * Ph_p
    P2_p = (1 - zeta) / 2 * Ph_p
    P1_m = (M1**2 + RT2) / (2 * P1_p)
    P2_m = (M2**2 + RT2) / (2 * P2_p)

    # Check on-shell conditions in DHF: 2 P^+ P^- - P_T^2 = M^2
    assert sp.simplify(2 * P1_p * P1_m - RT2 - M1**2) == 0
    assert sp.simplify(2 * P2_p * P2_m - RT2 - M2**2) == 0

    # Total momentum P_h = P_1 + P_2 in DHF
    Ph_m = sp.simplify(P1_m + P2_m)
    Mh2_from_Ph = sp.simplify(2 * Ph_p * Ph_m)
    Mh2_claimed = 2 * M1**2 / (1 + zeta) + 2 * M2**2 / (1 - zeta) + 4 * RT2 / (1 - zeta**2)
    assert sp.simplify(Mh2_from_Ph - Mh2_claimed) == 0
    print("[PASS] M_h^2 = 2*M1^2/(1+zeta) + 2*M2^2/(1-zeta) + 4*R_T^2/(1-zeta^2)", flush=True)

    # Inverted R_T^2 formula
    Mh, RT2_sym = sp.symbols("M_h RT2", positive=True, real=True)
    Mh2_sym = 2 * M1**2 / (1 + zeta) + 2 * M2**2 / (1 - zeta) + 4 * RT2_sym / (1 - zeta**2)
    RT2_inv = sp.solve(sp.Eq(Mh**2, Mh2_sym), RT2_sym)[0]
    RT2_expected = (1 - zeta**2) / 4 * Mh**2 - (1 - zeta) / 2 * M1**2 - (1 + zeta) / 2 * M2**2
    assert sp.simplify(RT2_inv - RT2_expected) == 0
    print("[PASS] R_T^2 = (1-zeta^2)/4*M_h^2 - (1-zeta)/2*M1^2 - (1+zeta)/2*M2^2", flush=True)

    # Convert DHF 4-vectors to Cartesian (v^0, v^1, v^2, v^3)
    def lc_to_cart(vp, vm, vx, vy):
        return sp.Matrix([(vp + vm) / sp.sqrt(2), vx, vy, (vp - vm) / sp.sqrt(2)])

    # Express P_h^- = M_h^2 / (2 Ph_p)
    Ph_cart = lc_to_cart(Ph_p, Mh**2 / (2 * Ph_p), 0, 0)

    # Rapidity y_h = ln(sqrt(2) Ph_p / M_h)
    exp_y = sp.sqrt(2) * Ph_p / Mh
    exp_my = Mh / (sp.sqrt(2) * Ph_p)
    cosh_y = sp.simplify((exp_y + exp_my) / 2)
    sinh_y = sp.simplify((exp_y - exp_my) / 2)

    Lambda_cart = sp.Matrix([
        [cosh_y, 0, 0, -sinh_y],
        [0, 1, 0, 0],
        [0, 0, 1, 0],
        [-sinh_y, 0, 0, cosh_y],
    ])

    # Verify proper orthochronous Lorentz transformation
    assert sp.simplify(Lambda_cart.T * g * Lambda_cart - g) == sp.zeros(4)
    assert sp.simplify(Lambda_cart.det() - 1) == 0
    print("[PASS] Lambda_cart^T g Lambda_cart = g and det(Lambda_cart) = +1", flush=True)

    # Verify P_h* = (M_h, 0, 0, 0)
    Ph_prf = sp.simplify(Lambda_cart * Ph_cart)
    assert Ph_prf == sp.Matrix([Mh, 0, 0, 0])
    print("[PASS] Lambda_cart * P_h(DHF) = (M_h, 0, 0, 0)", flush=True)

    # Verify PRF momenta from PRF variables (kx*, ky*, kz*) using exact on-shell algebra
    kx, ky, kz = sp.symbols("kx_s ky_s kz_s", real=True)
    E1s, E2s = sp.symbols("E1_s E2_s", positive=True, real=True)
    k2 = kx**2 + ky**2 + kz**2
    Mh_s = E1s + E2s

    # Verify E1* - E2* = (M1^2 - M2^2)/M_h
    assert_zero_on_shell((E1s - E2s) * Mh_s - (M1**2 - M2**2), E1s, E2s, M1, M2, k2)
    E1s_alt = Mh_s / 2 + (M1**2 - M2**2) / (2 * Mh_s)
    assert_zero_on_shell(E1s - E1s_alt, E1s, E2s, M1, M2, k2)

    # zeta from P1*+ / Ph*+ = (1 + zeta)/2 = (E1* + kz*)/M_h
    zeta_k = 2 * (E1s + kz) / Mh_s - 1
    # Check both claimed forms of kz*
    kz_form1 = (1 + zeta_k) / 2 * Mh_s - E1s
    kz_form2 = zeta_k / 2 * Mh_s - (M1**2 - M2**2) / (2 * Mh_s)
    assert_zero_on_shell(kz_form1 - kz, E1s, E2s, M1, M2, k2)
    assert_zero_on_shell(kz_form2 - kz, E1s, E2s, M1, M2, k2)
    print("[PASS] k_z* = (1+zeta)/2 * M_h - E1* = (zeta/2)*M_h - (M1^2-M2^2)/(2*M_h)", flush=True)

    # Check M_h^2(zeta(k*), R_T=k_T*) == (E1* + E2*)^2 identically
    Mh2_sub = Mh2_claimed.subs({zeta: zeta_k, RTx: kx, RTy: ky})
    assert_zero_on_shell(Mh2_sub - Mh_s**2, E1s, E2s, M1, M2, k2)
    print("[PASS] M_h^2(zeta(k*), k_T*) == (E1* + E2*)^2 identically", flush=True)

    # Check threshold limit k* -> 0 (E1* -> M1, E2* -> M2)
    zeta_0 = sp.simplify(zeta_k.subs({kx: 0, ky: 0, kz: 0, E1s: M1, E2s: M2}))
    assert sp.simplify(zeta_0 - (M1 - M2) / (M1 + M2)) == 0
    assert sp.simplify((1 - zeta_0**2) - 4 * M1 * M2 / (M1 + M2)**2) == 0
    print(f"[PASS] Threshold zeta(0) = {zeta_0}, 1 - zeta(0)^2 = 4*M1*M2/(M1+M2)^2", flush=True)


def check_2_exact_jacobian_prf() -> None:
    banner("2. Exact 3D Jacobian |d(zeta, R_T)/d^3 k*| and Prefactor Cancellation")

    M1, M2 = sp.symbols("M1 M2", positive=True, real=True)
    kx, ky, kz = sp.symbols("kx ky kz", real=True)
    k2 = kx**2 + ky**2 + kz**2
    E1_expr = sp.sqrt(M1**2 + k2)
    E2_expr = sp.sqrt(M2**2 + k2)
    E1s, E2s = sp.symbols("E1_s E2_s", positive=True, real=True)

    zeta_expr = (2 * kz + E1_expr - E2_expr) / (E1_expr + E2_expr)
    J_mat = sp.Matrix([zeta_expr, kx, ky]).jacobian([kx, ky, kz])
    J_det_raw = J_mat.det().subs({E1_expr: E1s, E2_expr: E2s})
    Mh_s = E1s + E2s
    zeta_s = (2 * kz + E1s - E2s) / Mh_s
    J_claimed = (1 - zeta_s**2) * Mh_s / (2 * E1s * E2s)
    assert_zero_on_shell(J_det_raw - J_claimed, E1s, E2s, M1, M2, k2)
    print("[PASS] det[d(zeta, RTx, RTy)/d(kx*, ky*, kz*)] = (1 - zeta^2)*M_h / (2*E1**E2*)", flush=True)

    # Also check positivity numerically at random unequal-mass points
    rng = np.random.default_rng(42)
    f_det = sp.lambdify((M1, M2, kx, ky, kz), J_mat.det(), "numpy")
    f_clm = sp.lambdify((M1, M2, kx, ky, kz), J_claimed.subs({E1s: E1_expr, E2s: E2_expr}), "numpy")
    for _ in range(20):
        m1, m2 = rng.uniform(0.14, 2.0, 2)
        kv = rng.uniform(-1.5, 1.5, 3)
        val1 = f_det(m1, m2, *kv)
        val2 = f_clm(m1, m2, *kv)
        assert val1 > 0 and np.isclose(val1, val2, rtol=1e-13, atol=1e-15)
    print("[PASS] Numerical spot-checks (20 random unequal-mass points): exact match & > 0", flush=True)

    # Verify (1 - zeta^2) cancellation in D_tilde_1
    z, Nc, Ph_p = sp.symbols("z Nc Ph_p", positive=True, real=True)
    pref_D1_q = z / (32 * sp.pi**3 * (1 - zeta_s**2) * Nc)
    pref_Dtilde_q = sp.cancel(J_claimed * pref_D1_q)
    pref_Dtilde_q_expected = z * Mh_s / (64 * sp.pi**3 * E1s * E2s * Nc)
    assert sp.cancel(pref_Dtilde_q - pref_Dtilde_q_expected) == 0
    print("[PASS] Quark PRF extDiFF prefactor = z * M_h / (64*pi^3 * E1* * E2* * Nc)", flush=True)

    # Gluon PRF extDiFF prefactor
    pref_D1_g = z**2 / (16 * sp.pi**3 * (1 - zeta_s**2) * Ph_p * (Nc**2 - 1))
    pref_Dtilde_g = sp.cancel(J_claimed * pref_D1_g)
    pref_Dtilde_g_expected = z**2 * Mh_s / (32 * sp.pi**3 * E1s * E2s * Ph_p * (Nc**2 - 1))
    assert sp.cancel(pref_Dtilde_g - pref_Dtilde_g_expected) == 0
    print("[PASS] Gluon PRF extDiFF prefactor = z^2 * M_h / (32*pi^3 * E1* * E2* * Ph^+ * (Nc^2-1))", flush=True)


def check_3_pitonyak_and_kang_jacobians() -> None:
    banner("3. Pitonyak (2024) & Kang (2025) Parton-Frame / DHF / M_h Jacobians")

    z, Nc = sp.symbols("z Nc", positive=True, real=True)
    zeta, kTx, kTy, RTx, RTy = sp.symbols("zeta kTx kTy RTx RTy", real=True)

    # Parton frame variables in terms of DHF (z, zeta, k_T, R_T)
    z1 = z * (1 + zeta) / 2
    z2 = z * (1 - zeta) / 2
    P1x = -z1 * kTx + RTx
    P1y = -z1 * kTy + RTy
    P2x = -z2 * kTx - RTx
    P2y = -z2 * kTy - RTy

    J_6 = sp.Matrix([z1, z2, P1x, P1y, P2x, P2y]).jacobian([z, zeta, kTx, kTy, RTx, RTy])
    J_6_abs = sp.simplify(sp.Abs(J_6.det()))
    assert sp.simplify(J_6_abs - z**3 / 2) == 0
    print("[PASS] |d(z1, z2, P1_perp, P2_perp) / d(z, zeta, k_T, R_T)| = z^3 / 2")

    # Verify Pitonyak Eq. (4) -> Eq. (14)-(15) prefactor
    pref_parton_q = 1 / (64 * sp.pi**3 * z1 * z2 * Nc)
    pref_dhf_q = sp.simplify(J_6_abs * pref_parton_q)
    assert sp.simplify(pref_dhf_q - z / (32 * sp.pi**3 * (1 - zeta**2) * Nc)) == 0
    print("[PASS] Pitonyak Eq. (4) * (z^3/2) = z / (32*pi^3*(1-zeta^2)*Nc) [Eq. (15)]")

    # Verify Kang et al. (2025) Eq. (1): variables (z1, z2, k_T, R_T)
    z1s, z2s = sp.symbols("z1s z2s", positive=True, real=True)
    P1x_k = -z1s * kTx + RTx
    P1y_k = -z1s * kTy + RTy
    P2x_k = -z2s * kTx - RTx
    P2y_k = -z2s * kTy - RTy
    J_kang = sp.Matrix([z1s, z2s, P1x_k, P1y_k, P2x_k, P2y_k]).jacobian([z1s, z2s, kTx, kTy, RTx, RTy])
    J_kang_abs = sp.simplify(sp.Abs(J_kang.det()))
    assert sp.simplify(J_kang_abs - (z1s + z2s)**2) == 0
    pref_kang = sp.simplify(J_kang_abs / (64 * sp.pi**3 * z1s * z2s))
    assert sp.simplify(pref_kang - (z1s + z2s)**2 / (64 * sp.pi**3 * z1s * z2s)) == 0
    print("[PASS] Kang et al. (2025) Eq. (1) prefactor = (z1+z2)^2 / (64*pi^3*z1*z2)")

    # Verify Pitonyak Eq. (17) / Comment Eq. (4c): (z, zeta, k_T, M_h, phi_RT)
    M1, M2, Mh = sp.symbols("M1 M2 Mh", positive=True, real=True)
    phiR = sp.symbols("phiR", real=True)
    RT_mag = sp.sqrt((1 - zeta**2) / 4 * Mh**2 - (1 - zeta) / 2 * M1**2 - (1 + zeta) / 2 * M2**2)
    # Jacobian |d(RTx, RTy) / d(Mh, phiR)| = RT * |dRT/dMh| = (1/2) * |d(RT^2)/dMh|
    J_RT_Mh = sp.simplify(sp.diff(RT_mag**2, Mh) / 2)
    assert sp.simplify(J_RT_Mh - (1 - zeta**2) * Mh / 4) == 0
    # Integrate over phiR in [0, 2*pi): factor 2*pi * (1-zeta^2)*Mh/4 = (pi/2)*Mh*(1-zeta^2)
    assert sp.simplify(2 * sp.pi * J_RT_Mh - sp.pi / 2 * Mh * (1 - zeta**2)) == 0
    # Combined prefactor for D_1(z, M_h): (pi/2)*Mh*(1-zeta^2) * z/(32*pi^3*(1-zeta^2)) = z*Mh/(64*pi^2)
    pref_Mh = sp.simplify((sp.pi / 2 * Mh * (1 - zeta**2)) * (z / (32 * sp.pi**3 * (1 - zeta**2))))
    assert sp.simplify(pref_Mh - z * Mh / (64 * sp.pi**2)) == 0
    print("[PASS] Pitonyak Eq. (17) & Comment Eq. (4c): D_1(z, M_h) prefactor = z*M_h/(64*pi^2)")

    # Verify null-rotation invariance of xi^+ = 0, k.xi, and dxi^- d^2xi_T
    kp, xim, xix, xiy = sp.symbols("k_p xi_m xi_x xi_y", real=True)
    xim_p = xim - (kTx * xix + kTy * xiy) / kp
    xix_p, xiy_p = xix, xiy
    J_null = sp.Matrix([xim_p, xix_p, xiy_p]).jacobian([xim, xix, xiy])
    assert sp.simplify(J_null.det() - 1) == 0
    assert sp.simplify(kp * xim_p - (kp * xim - kTx * xix - kTy * xiy)) == 0
    print("[PASS] Null rotation (DHF <-> Parton frame): unit Jacobian & k.xi invariant")


def check_4_spacetime_and_bs_coordinates() -> None:
    banner("4. Spacetime Mapping (DHF <-> PRF) & Wightman-Garding Relative Momentum")

    M1, M2, Ph_p = sp.symbols("M1 M2 Ph_p", positive=True, real=True)
    kx, ky, kz = sp.symbols("kx ky kz", real=True)
    E1s = sp.sqrt(M1**2 + kx**2 + ky**2 + kz**2)
    E2s = sp.sqrt(M2**2 + kx**2 + ky**2 + kz**2)
    Mh = E1s + E2s

    # PRF 4-momenta
    P1s = sp.Matrix([E1s, kx, ky, kz])
    P2s = sp.Matrix([E2s, -kx, -ky, -kz])
    Phs = P1s + P2s
    g = sp.diag(1, -1, -1, -1)

    # Wightman-Garding / Bethe-Salpeter relative momentum q_BS
    alpha = sp.simplify((M1**2 - M2**2) / Mh**2)
    qBS = sp.simplify((E2s / Mh) * P1s - (E1s / Mh) * P2s)
    assert qBS == sp.Matrix([0, kx, ky, kz])
    assert sp.simplify((Phs.T * g * qBS)[0]) == 0
    assert sp.simplify(qBS - ((P1s - P2s) / 2 - (alpha / 2) * Phs)) == sp.zeros(4, 1)
    print("[PASS] q_BS^* = (0, k*) and P_h . q_BS = 0 identically for arbitrary M1 != M2")

    # Verify covariant phase split P1.x1 + P2.x2 = P_h.X_CM + q_BS.x
    t1, x1, y1, z1, t2, x2, y2, z2 = sp.symbols("t1 x1 y1 z1 t2 x2 y2 z2", real=True)
    X1 = sp.Matrix([t1, x1, y1, z1])
    X2 = sp.Matrix([t2, x2, y2, z2])
    XCM = (E1s / Mh) * X1 + (E2s / Mh) * X2
    xrel = X1 - X2
    lhs = (P1s.T * g * X1 + P2s.T * g * X2)[0]
    rhs = (Phs.T * g * XCM + qBS.T * g * xrel)[0]
    assert sp.simplify(lhs - rhs) == 0
    assert sp.simplify((qBS.T * g * xrel)[0] + (kx * (x1 - x2) + ky * (y1 - y2) + kz * (z1 - z2))) == 0
    print("[PASS] P1.x1 + P2.x2 = P_h.X_CM + q_BS.x with q_BS.x = -k*.r* (independent of Delta t*)")

    # Verify equal-time PRF hypersurface Delta t* = 0 in DHF light-cone coordinates
    xp, xm = sp.symbols("x_p x_m", real=True)
    exp_y = sp.sqrt(2) * Ph_p / Mh
    exp_my = Mh / (sp.sqrt(2) * Ph_p)
    dt_star = (exp_my * xp + exp_y * xm) / sp.sqrt(2)
    xm_eqtime = sp.solve(sp.Eq(dt_star, 0), xm)[0]
    assert sp.simplify(xm_eqtime + (Mh**2 / (2 * Ph_p**2)) * xp) == 0
    # Also check P_h . x = Ph_p * xm + (Mh^2 / (2 Ph_p)) * xp = 0
    assert sp.simplify((Ph_p * xm + (Mh**2 / (2 * Ph_p)) * xp).subs(xm, xm_eqtime)) == 0
    print("[PASS] PRF equal-time Delta t* = 0 <=> P_h.x = 0 <=> x^- = -exp(-2 y_h) x^+")

    # Verify light-cone xi^+ = 0 in PRF: t_xi* + z_xi* = 0 and k^+ xi^- = k*^+ xi*^-
    z_var, xim = sp.symbols("z xim", positive=True, real=True)
    kp = Ph_p / z_var
    kps = exp_my * kp
    xims = exp_y * xim
    assert sp.simplify(kp * xim - kps * xims) == 0
    print("[PASS] Light-cone xi^+ = 0 <=> t_xi* + z_xi* = 0 and k^+ xi^- = k*^+ xi*^-")


def check_5_two_body_phase_space_jacobian() -> None:
    banner("5. Exact 6D Two-Body Phase-Space Jacobian d^3P1 d^3P2 <-> d^3P_h d^3k*")

    # Numerical check of full 6x6 Jacobian for arbitrary 3D boost (not just along z!)
    def boost_prf_to_lab(p_star, P_h_vec, M_h):
        # Standard Lorentz boost from PRF (Ph*=(M_h, 0)) to lab (E_h, P_h_vec)
        E_h = np.sqrt(M_h**2 + np.dot(P_h_vec, P_h_vec))
        beta = P_h_vec / E_h
        b2 = np.dot(beta, beta)
        gamma = E_h / M_h
        e_s, v_s = p_star[0], p_star[1:]
        bp = np.dot(beta, v_s)
        e_lab = gamma * (e_s + bp)
        if b2 > 1e-15:
            v_lab = v_s + ((gamma - 1.0) / b2 * bp + gamma * e_s) * beta
        else:
            v_lab = v_s.copy()
        return e_lab, v_lab

    def map_Ph_kstar_to_P1_P2(x6, m1, m2):
        Ph_vec = x6[:3]
        k_vec = x6[3:]
        E1s = np.sqrt(m1**2 + np.dot(k_vec, k_vec))
        E2s = np.sqrt(m2**2 + np.dot(k_vec, k_vec))
        Mh = E1s + E2s
        _, P1 = boost_prf_to_lab(np.array([E1s, *k_vec]), Ph_vec, Mh)
        _, P2 = boost_prf_to_lab(np.array([E2s, *(-k_vec)]), Ph_vec, Mh)
        return np.concatenate([P1, P2])

    rng = np.random.default_rng(123)
    eps = 1e-6
    for trial in range(15):
        m1, m2 = rng.uniform(0.14, 1.5, 2)
        Ph_vec = rng.uniform(-10.0, 10.0, 3)
        k_vec = rng.uniform(-0.8, 0.8, 3)
        x0 = np.concatenate([Ph_vec, k_vec])

        # Compute numerical 6x6 Jacobian d(P1, P2)/d(P_h, k*)
        J = np.zeros((6, 6))
        for j in range(6):
            dx = np.zeros(6)
            dx[j] = eps
            J[:, j] = (map_Ph_kstar_to_P1_P2(x0 + dx, m1, m2)
                       - map_Ph_kstar_to_P1_P2(x0 - dx, m1, m2)) / (2 * eps)
        det_num = abs(np.linalg.det(J))

        # Analytic formula: |d(P1, P2)/d(P_h, k*)| = (E1 * E2 * M_h) / (E_h * E1* * E2*)
        P12 = map_Ph_kstar_to_P1_P2(x0, m1, m2)
        P1, P2 = P12[:3], P12[3:]
        E1 = np.sqrt(m1**2 + np.dot(P1, P1))
        E2 = np.sqrt(m2**2 + np.dot(P2, P2))
        E1s = np.sqrt(m1**2 + np.dot(k_vec, k_vec))
        E2s = np.sqrt(m2**2 + np.dot(k_vec, k_vec))
        Mh = E1s + E2s
        Eh = np.sqrt(Mh**2 + np.dot(Ph_vec, Ph_vec))
        assert np.isclose(Eh, E1 + E2, rtol=1e-13)
        det_exact = (E1 * E2 * Mh) / (Eh * E1s * E2s)
        assert np.isclose(det_num, det_exact, rtol=1e-8)

    print("[PASS] Full 3D 6x6 Jacobian |d(P1,P2)/d(P_h,k*)| = (E1*E2*M_h)/(E_h*E1**E2*) [15 trials]")

    # Symbolic check of e+e- CM frame phase space d^3P_h / E_h = (z_h Q^2 / 4) sqrt(1 - 4 M_h^2/(z_h^2 Q^2)) dz_h dOmega_h
    Q, zh, Mh = sp.symbols("Q z_h M_h", positive=True, real=True)
    Eh = zh * Q / 2
    P_mag = sp.sqrt(Eh**2 - Mh**2)
    # P^2 dP / E = P dE = P (Q/2) dz_h
    jac_ee = sp.simplify(P_mag * sp.diff(Eh, zh))
    jac_ee_expected = zh * Q**2 / 4 * sp.sqrt(1 - 4 * Mh**2 / (zh**2 * Q**2))
    assert sp.simplify(jac_ee - jac_ee_expected) == 0
    print("[PASS] d^3P_h / E_h = (z_h Q^2 / 4) * sqrt(1 - 4 M_h^2/(z_h^2 Q^2)) dz_h dOmega_h")

    # Verify angular normalizations of T and L cross sections
    th = sp.symbols("theta", real=True)
    int_T = sp.integrate(2 * sp.pi * sp.sin(th) * 3 / (16 * sp.pi) * (1 + sp.cos(th)**2), (th, 0, sp.pi))
    int_L = sp.integrate(2 * sp.pi * sp.sin(th) * 3 / (8 * sp.pi) * sp.sin(th)**2, (th, 0, sp.pi))
    assert int_T == 1 and int_L == 1
    print("[PASS] Angular normalizations: int dOmega [3/(16pi)(1+cos^2 th)] = 1, [3/(8pi)sin^2 th] = 1")


def check_6_threshold_expansions_and_barrier4() -> None:
    banner("6. Small-|k*| Expansions (E1* E2* / M_h and z_h1 * z_h2) & Normalization N")

    M1, M2, zh = sp.symbols("M1 M2 z_h", positive=True, real=True)
    kx, ky, kz, eps = sp.symbols("kx ky kz eps", real=True)
    # Scale k* -> eps * k* to extract exact series in eps
    k2 = eps**2 * (kx**2 + ky**2 + kz**2)
    E1s = sp.sqrt(M1**2 + k2)
    E2s = sp.sqrt(M2**2 + k2)
    Mh = E1s + E2s
    mu12 = M1 * M2 / (M1 + M2)

    # Expansion of E1* E2* / M_h
    ratio_E = sp.series(E1s * E2s / Mh, eps, 0, 3).removeO()
    ratio_E_expected = mu12 * (1 + k2 / 2 * (1 / M1**2 + 1 / M2**2 - 1 / (M1 * M2)))
    assert sp.simplify(ratio_E - ratio_E_expected) == 0
    print("[PASS] E1* E2* / M_h = mu12 * [1 + (k*^2/2)*(1/M1^2 + 1/M2^2 - 1/(M1 M2)) + O(k*^4)]")

    # Expansion of z_h1 * z_h2 = z_h^2 (1 - zeta^2) / 4
    zeta = (2 * eps * kz + E1s - E2s) / Mh
    zh1_zh2 = sp.series(zh**2 * (1 - zeta**2) / 4, eps, 0, 2).removeO()
    zh1_0 = M1 / (M1 + M2) * zh
    zh2_0 = M2 / (M1 + M2) * zh
    zh1_zh2_expected = zh1_0 * zh2_0 * (1 - (M1 - M2) / (M1 * M2) * eps * kz)
    assert sp.simplify(zh1_zh2 - zh1_zh2_expected) == 0
    print("[PASS] z_h1 * z_h2 = z_h1^(0)*z_h2^(0) * [1 - ((M1-M2)/(M1*M2))*k_z* + O(k*^2)]")
    print("       (Linear O(k_z*) slope vanishes identically iff M1 == M2, or under 4pi angle average)")

    # Verify threshold kinematic ratio: [4 E1* E2* / (M_h z_h Q^2)] / [(4/(z_h1 Q^2))*(4/(z_h2 Q^2))]
    Q = sp.symbols("Q", positive=True, real=True)
    kin_num = 4 * mu12 / (zh * Q**2)
    kin_den = (4 / (zh1_0 * Q**2)) * (4 / (zh2_0 * Q**2))
    kin_ratio = sp.simplify(kin_num / kin_den)
    kin_ratio_expected = zh * Q**2 * mu12**2 / (4 * (M1 + M2))
    assert sp.simplify(kin_ratio - kin_ratio_expected) == 0
    print("[PASS] Threshold kinematic prefactor ratio = z_h * Q^2 * mu12^2 / (4*(M1 + M2))")


def check_7_quantum_statistics_hbt() -> None:
    banner("7. Free-Particle Limit (V_12 -> 0): Spin-Averaged HBT Weights & Gaussian Check")

    # Check sum_{S=0}^{2s} [(2S+1)/(2s+1)^2] * (-1)^S = (-1)^{2s} / (2s+1)
    for two_s in range(0, 7):
        s = sp.Rational(two_s, 2)
        total_w = sum(sp.Rational(2 * S + 1, (two_s + 1)**2) for S in range(two_s + 1))
        assert total_w == 1
        avg_sign = sum(sp.Rational(2 * S + 1, (two_s + 1)**2) * (-1)**S for S in range(two_s + 1))
        expected = sp.Rational((-1)**two_s, two_s + 1)
        assert avg_sign == expected
        # Also verify w_sym - w_anti = 1/(2s+1) and (-1)^{2s}*(w_sym - w_anti)
        w_sym = sp.Rational(s + 1, 2 * s + 1)
        w_anti = sp.Rational(s, 2 * s + 1)
        assert w_sym + w_anti == 1
        assert (-1)**two_s * (w_sym - w_anti) == expected
        print(f"  s = {str(s):>3s} ({'boson  ' if two_s % 2 == 0 else 'fermion'}): "
              f"sum w_S (-1)^S = {str(avg_sign):>5s}, C(0) = {1 + avg_sign}")
    print("[PASS] Exact spin-averaged HBT coefficient (-1)^(2s)/(2s+1) verified for s=0..3")

    # Verify 3D Gaussian Fourier integral: S(r*) = (4 pi R^2)^(-3/2) exp(-r*^2 / (4 R^2))
    R = sp.symbols("R", positive=True, real=True)
    kx, ky, kz, rx, ry, rz = sp.symbols("kx ky kz rx ry rz", real=True)
    S_1d = sp.exp(-rx**2 / (4 * R**2)) / sp.sqrt(4 * sp.pi * R**2)
    norm_1d = sp.integrate(S_1d, (rx, -sp.oo, sp.oo))
    assert sp.simplify(norm_1d - 1) == 0
    ft_1d = sp.simplify(sp.integrate(S_1d * sp.cos(2 * kx * rx), (rx, -sp.oo, sp.oo)))
    assert sp.simplify(ft_1d - sp.exp(-4 * kx**2 * R**2)) == 0
    # 3D product gives exp(-4 k*^2 R^2) = exp(-q*^2 R^2) with q* = 2 k*
    print("[PASS] 3D Gaussian source Fourier transform: int d^3r* S(r*) cos(2 k*.r*) = exp(-4 k*^2 R^2)")


if __name__ == "__main__":
    check_1_dhf_and_prf_kinematics()
    check_2_exact_jacobian_prf()
    check_3_pitonyak_and_kang_jacobians()
    check_4_spacetime_and_bs_coordinates()
    check_5_two_body_phase_space_jacobian()
    check_6_threshold_expansions_and_barrier4()
    check_7_quantum_statistics_hbt()
    print("\nALL KINEMATIC, BOOST, PHASE-SPACE, PREFACTOR, AND HBT CHECKS PASSED (0 ERRORS).")
