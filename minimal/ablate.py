"""按 README 的四层逐项消融。仅用标准库；数值检查不是 QCD 匹配。"""

import argparse
from cmath import exp as phase_exp
from math import atan, exp, hypot, isclose, log, log1p, pi, sqrt


def compare(label, before, after, expected_change):
    """每行只动一个开关。末列和独立手算值比较，失败即非零退出。"""
    change = after - before
    if not isclose(change, expected_change, rel_tol=1e-10, abs_tol=1e-12):
        raise AssertionError(f"{label}: 变化 {change}，预期 {expected_change}")
    print(f"  {label}: {before:.9g} → {after:.9g}  (差 {change:+.9g})")


def two_sites(g, wave=(1, -1), midpoint=1j):
    """附录 D：g 是两端的等时生产振幅。返回保留振幅、未归一化 KP 主项和误差上界。"""
    left, right = g
    psi_left, psi_right = wave
    amplitude = psi_left.conjugate()*left + psi_right.conjugate()*right
    off = left * right.conjugate()        # 未归一化双点核的非对角元
    same = abs(left*psi_left)**2 + abs(right*psi_right)**2
    kp = same + 2*off.real*abs(midpoint)**2
    bound = 2*abs(off)*abs(psi_left.conjugate()*psi_right - abs(midpoint)**2)
    # 按相减前的各项定容差，避免大振幅或强抵消时误报。
    scale = max(1, same, abs(amplitude)**2, 2*abs(off)*abs(midpoint)**2)
    if abs(abs(amplitude)**2 - kp) > bound + 1e-12*scale:
        raise AssertionError("超出对角近似误差界")
    return amplitude, kp, bound


def plane(beta, qx, qy=0):
    """附录 A：beta 是虚奇项的倍数；接口参数 qx、qy 对应 k₁*、k₂*，不是 Wigner 动量。"""
    k1_star, k2_star = qx, qy
    gaussian = exp(-k1_star**2 - k2_star**2)  # S_R 的傅里叶振幅，R=1
    first = -2j * k1_star * gaussian
    return abs(gaussian + 1j * beta * first)**2 + (2 - beta**2) * abs(first)**2


def threshold(eta, f_over_r):
    """原稿式 (3.6a,b)：f_over_r 为 f₀/Rₛ；η=0 表示 KP 极限。"""
    if not 0 <= eta <= 1:
        raise ValueError("高斯模型要求 0 ≤ eta ≤ 1")
    rs_i1_over_i0 = sqrt(2 / (pi * (1 + eta**2)))
    t = (1 - eta) / (1 + eta)             # 避免 η≈1 时两个小量相除
    rs2_i2_over_i0 = 4 / (pi * (1 + eta)**2) * (atan(t) / t if t else 1)
    return 1 + 2 * f_over_r * rs_i1_over_i0 + f_over_r**2 * rs2_i2_over_i0


def L0():
    print("L0  从双点核到 KP")
    amplitude, kp, bound = two_sites((1, -1))
    compare("两点例，改用 KP（恰好饱和误差界）", abs(amplitude)**2, kp, -bound)
    for k in (0.01, 0.005):
        compare(f"双点与 KP 之差，去奇部 k₁*={k}", plane(1, k) - 1, plane(0, k) - 1,
                -4 * k * exp(-2 * k**2))
    compare("双点与 KP 之差，改为横向探针", plane(1, .01) - 1, plane(1, 0, .01) - 1,
            -0.0408 * exp(-.0002))
    compare("双点配对，虚奇项加倍后失去半正定性", plane(1, -.5), plane(2, -.5), -2 * exp(-.5))
    compare("阈值关联，η=0.01→0", threshold(.01, 1), threshold(0, 1), .012713016855516)
    # 同一对源的 Rₛ 为 1、2；只改变 f₀。比较两个 KP 值的差。
    def contrast(f0):
        return threshold(0, f0) - threshold(0, f0 / 2)
    compare("两源 KP 差，关闭末态相互作用", contrast(1), contrast(0), -sqrt(2/pi) - .75)


def intensity(theta, spectator):
    """附录 C：theta 是原稿式 (2.23) 的时间相位角，spectator 是同一末态的三体修正。"""
    value = abs((1 + phase_exp(1j * theta)) / 2 + spectator)**2
    bound = abs(theta) / 2 + abs(spectator)   # 保留振幅为 1
    limit = 2*bound + bound**2
    if abs(value - 1) > limit + 1e-12 * max(1, value, limit):
        raise AssertionError("超出匹配误差界")
    return value


def spectator_cut(k, b, inverse):
    """附录 H：固定 z=2/3 的横动量积分；k、上限 b、逆散射长度均以 M 为单位。"""
    if k <= 0 or b < 0:
        raise ValueError("要求 k > 0、b ≥ 0")
    v = k / hypot(1, k)
    plus = 1 + v
    if b == 0:
        return 0.0
    # 由 (1-v²)k²=v² 得到横向宽度。先缩放，再算 log(1+(b/width)²)，
    # 固定 b 的共振极限下也不直接平方发散的比值。
    scale = max(v, abs(inverse))
    width_scaled = hypot(v/scale/plus, 2*(inverse/scale)/sqrt(plus))
    x = log(b) - log(scale) - log(width_scaled)
    return 4*pi/plus * (2*max(x, 0) + log1p(exp(-2*abs(x))))


def L1():
    print("L1  振幅平方与匹配误差")
    amplitude, remainder = 8, 1/8
    compare("产额差，漏掉干涉", abs(amplitude+remainder)**2 - abs(amplitude)**2,
            abs(remainder)**2, -2)
    full = intensity(pi/2, 1/4)
    compare("产额，去时间相位", full, intensity(0, 1/4), 3/4)
    compare("产额，去旁观者余项", full, intensity(pi/2, 0), -5/16)
    compare("产额，余项已关再去相位", intensity(pi/2, 0), intensity(0, 0), 1/2)
    compare("固定 z，解除旁观者共振（横动量积分）", spectator_cut(.01, .01, 0),
            spectator_cut(.01, .01, -1), -8.748833015267515)


def ratio(weights=(1, 1), spectator=1/4, hard=1/8, kp=False, *, midpoint=1j):
    """原稿 §5.1 的截面比值 C，保留修订稿的余项；合并两个通道后再除以 D。"""
    cross_section, D = hard, 0
    for weight, g, remainder in zip(weights, [(1, -1), (1, 0)], [0, spectator], strict=True):
        baseline = abs(sum(g))**2         # 原稿式 (2.30)：常数探针 (1, 1)
        amplitude, diagonal, _ = two_sites(g, midpoint=midpoint)
        error = abs(amplitude+remainder)**2 - abs(amplitude)**2  # 不随 KP 开关改变
        cross_section += weight * ((diagonal if kp else abs(amplitude)**2) + error)
        D += weight * baseline
    return cross_section / D if D else None


def L2():
    print("L2  截面比值 C")
    full = ratio()
    compare("只把主项换成 KP", full, ratio(kp=True), -4)
    compare("只去匹配余项", full, ratio(spectator=0), -9/16)
    compare("只去硬过程余项", full, ratio(hard=0), -1/8)
    compare("原例，误删零基线通道", full, ratio((0, 1)), -4)
    # 原例中 KP 与删通道同值。只改变中点的模，再从同一个完整值分别比较。
    midpoint = 0.5j
    reference = ratio(midpoint=midpoint)
    compare("中点 i/2，只换 KP", reference, ratio(kp=True, midpoint=midpoint), -5/2)
    compare("中点 i/2，只删第一通道", reference, ratio((0, 1), midpoint=midpoint), -4)
    clean = ratio(spectator=0, hard=0)
    compare("无余项，误删零基线通道", clean, ratio((0, 1), spectator=0, hard=0), -4)
    if ratio(weights=(1, 0)) is not None:
        raise AssertionError("总基线为零时不应返回比值")
    print("  只留第一通道: D=0，比值未定义")


def slopes(extra=(0, 0), evolve_h=True):
    """附录 E：返回 D 和 S₁₂ 首格对 ln μ² 的导数。"""
    F1, F2 = (1, 1), (1, 2)
    H1, H2 = 1, 2
    # P₂₁⁽ᵀ⁾=1，P₁₂⁽ᵀ⁾=2。extra 只加到第一通道的导数上。
    dH1, dH2 = (-2*H2, -H1) if evolve_h else (0, 0)
    N = [H1*x + H2*y for x, y in zip(F1, F2)]
    dN = [dH1*x + dH2*y + H1*(y+r) + H2*2*x
          for x, y, r in zip(F1, F2, extra, strict=True)]
    D, dD = sum(N), sum(dN)
    return dD, (dN[0] - N[0] / D * dD) / D


def L3():
    print("L3  总基线 D 与归一化源 S₁₂")
    base, shape = slopes()
    compare("首格导数，只在核侧增加 F₂ 混合", shape, slopes(extra=(1, 2))[1], -1/64)
    compare("首格导数，冻结硬系数", shape, slopes(evolve_h=False)[1], 7/64)
    scaled_base, scaled_shape = slopes(extra=(3, 5))
    compare("整体缩放，基线导数", base, scaled_base, 8)
    compare("整体缩放，首格导数", shape, scaled_shape, 0)


if __name__ == "__main__":
    layers = {f.__name__: f for f in (L0, L1, L2, L3)}
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("layer", nargs="?", type=str.upper, choices=layers, help="省略则运行全部")
    layer = parser.parse_args().layer
    for run in ([layers[layer]] if layer else layers.values()):
        run()
    print("所选对照与手算一致。")
