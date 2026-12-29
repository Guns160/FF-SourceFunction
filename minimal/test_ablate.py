"""回归检查。与主程序分开，以便只读四层推导时可以跳过。"""

import cmath
import math
from pathlib import Path
from runpy import run_path
from types import SimpleNamespace
import unittest

# 在 python -I 下仅加载本文件旁的实现，不依赖启动目录或 PYTHONPATH。
model = SimpleNamespace(**run_path(str(Path(__file__).with_name('ablate.py'))))


class Ablations(unittest.TestCase):
    def test_L0_two_sites(self):
        # 用复值轮廓和波检查共轭；再检查两通道的 KP 误差界。
        a, kp, bound = model.two_sites((1, 1j), (1, 2j), 1)
        self.assertEqual((abs(a)**2, kp, bound), (9, 5, 2*math.sqrt(5)))
        for g, expected in [((1, -1), (2, 0, 4)), ((1, 0), (1, 1, 0))]:
            self.assertEqual(model.two_sites(g), expected)

    def test_L0_roundoff(self):
        # 常数波时误差严格为零，但复数取模再平方可能损失一位。
        a, kp, bound = model.two_sites((100, 300j), (1, 1), 1)
        self.assertEqual((kp, bound), (100000, 0))
        self.assertTrue(math.isclose(abs(a)**2, kp))

    def test_L0_integrate_kernel(self):
        # 横向高斯已归一。沿第一轴以 k₁* 直接积分双点核与平面波乘积。
        grid = [(i / 4, math.exp(-i*i/64) / (8*math.sqrt(math.pi))) for i in range(-48, 49)]
        for beta, k1_star in [(0, .01), (1, .01), (1, -.5), (2, -.5)]:
            c = sum(dx * dy * (1 + 2*x*y + 1j*beta*(x-y)) * cmath.exp(1j*k1_star*(y-x))
                    for x, dx in grid for y, dy in grid)
            self.assertAlmostEqual(c.imag, 0, places=11)
            self.assertAlmostEqual(c.real, model.plane(beta, k1_star), places=11)

    def test_L0_odd_term(self):
        for k_star in (.01, .005):
            self.assertAlmostEqual(model.plane(1, 0, k_star), model.plane(0, 0, k_star))
            odd = (model.plane(1, k_star) - model.plane(1, -k_star)) / (2*k_star)
            self.assertAlmostEqual(odd, 4*math.exp(-2*k_star*k_star), places=11)

    def test_L0_direction_average(self):
        # 固定 |k| 后只剩方向余弦的二次多项式，两点高斯求积精确。
        k = .2
        for beta in (0, 1):
            avg = sum(model.plane(beta, sign*k/math.sqrt(3), k*math.sqrt(2/3))
                      for sign in (-1, 1)) / 2
            self.assertAlmostEqual(avg, math.exp(-2*k*k)*(1+8*k*k/3), places=13)

    def test_L0_threshold(self):
        # 用反正弦形式独立检查反正切形式，含两个端点和弱散射。
        for eta in (0, .01, .5, .9999, 1):
            rho_c = (1 - eta**2) / (1 + eta**2)
            rs2_i2_over_i0 = 2*math.asin(rho_c)/(math.pi*(1-eta**2)) if eta != 1 else 1/math.pi
            for f0_over_rs in (-1, 0, .01, 1):
                expected = (1 + 2*f0_over_rs*math.sqrt(2/(math.pi*(1+eta**2)))
                            + f0_over_rs**2*rs2_i2_over_i0)
                self.assertAlmostEqual(model.threshold(eta, f0_over_rs), expected, places=12)
        for eta in (-.01, 1.01):
            with self.assertRaises(ValueError):
                model.threshold(eta, 1)

    def test_L1_time_and_spectator(self):
        no_time = [model.intensity(0, b) for b in (0, 1/4)]
        delayed = [model.intensity(math.pi/2, b) for b in (0, 1/4)]
        for value, expected in zip(no_time + delayed, (1, 25/16, 1/2, 13/16)):
            self.assertAlmostEqual(value, expected)
        self.assertAlmostEqual((delayed[1]-delayed[0]) - (no_time[1]-no_time[0]), -1/4)

    def test_L1_saturated_bound(self):
        # 同相干涉时恰好饱和上界，舍入不应变成物理违界。
        for b in (0.25, 1000.1):
            self.assertTrue(math.isclose(model.intensity(0, b), (1+b)**2, rel_tol=1e-12))

    def test_L1_fixed_z_cut(self):
        # H：从在壳四动量求 q²，直接积 p dp，不用对数公式。所有动量以 M 为单位。
        for k, b, inverse in [(.01, .01, 0), (.01, .01, -1), (.03, .25, 0), (.1, .25, -.2)]:
            energy = math.sqrt(1+k*k)
            dp, integral = b/20000, 0
            for j in range(20000):
                p = (j+.5)*dp
                pz = (k*k-p*p)/(2*energy)
                q2 = (energy*(energy-pz)-k*pz-1)/2
                integral += 2*math.pi*p*dp/(q2+inverse**2)
            self.assertTrue(math.isclose(model.spectator_cut(k, b, inverse), integral, rel_tol=1e-8))
        k = 1.e-8
        self.assertAlmostEqual(model.spectator_cut(k, k, 0), 4*math.pi*math.log(2), delta=1.e-7)
        self.assertAlmostEqual(model.spectator_cut(k, k, -1)/k**2, math.pi, places=12)
        self.assertEqual(model.spectator_cut(k, 0, 0), 0)
        # 与 b=k 的饱和不同，固定 b 的共振积分在 k 每缩小十倍时增长 8π ln 10。
        self.assertAlmostEqual(model.spectator_cut(1e-155, .25, 0) - model.spectator_cut(1e-154, .25, 0),
                               8*math.pi*math.log(10), places=10)

    def test_L2_zero_baseline(self):
        self.assertEqual(model.ratio(spectator=0, hard=0), 5)
        self.assertEqual(model.ratio((0, 1), spectator=0, hard=0), 1)
        self.assertIsNone(model.ratio((1, 0)))

    def test_L2_error_budget(self):
        self.assertEqual(model.ratio(), 1 + 4 + 9/16 + 1/8)
        self.assertEqual(model.ratio(kp=True, spectator=0, hard=0), 1)
        self.assertEqual(model.ratio(hard=0), 91/16 - 1/8)
        self.assertEqual(model.ratio(spectator=0), 91/16 - 9/16)

    def test_L2_kp_is_not_channel_deletion(self):
        # 两端、权重和余项固定。KP 保留第一通道的中点依赖，删通道则不保留。
        for midpoint, expected_kp in [(1j, 27/16), (0.5j, 51/16)]:
            with self.subTest(midpoint=midpoint):
                self.assertEqual(model.ratio(midpoint=midpoint), 91/16)
                self.assertEqual(model.ratio(kp=True, midpoint=midpoint), expected_kp)
                self.assertEqual(model.ratio((0, 1), midpoint=midpoint), 27/16)

    def test_L3_finite_differences(self):
        # 先变 H 和两行 F，再取归一化比值；不在这里用商法则。
        def values(t, extra, evolve):
            a, b = (1-4*t, 2-t) if evolve else (1, 2)
            x = a*(1+t*(1+extra[0])) + b*(1+2*t)
            y = a*(1+t*(2+extra[1])) + b*(2+2*t)
            return x+y, x/(x+y)

        h = 1e-6
        for extra, evolve in [((0, 0), True), ((0, 0), False), ((1, 2), True), ((3, 5), True)]:
            before = values(-h, extra, evolve)
            after = values(h, extra, evolve)
            for x, y, slope in zip(before, after, model.slopes(extra, evolve)):
                self.assertAlmostEqual((y-x)/(2*h), slope, delta=2e-9)


if __name__ == '__main__':
    unittest.main(verbosity=2)
