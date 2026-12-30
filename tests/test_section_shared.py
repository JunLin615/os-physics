from fractions import Fraction as Q
import unittest

from os_physics._section_meter import compare
from test_section_meter import setup


class CommonMode(unittest.TestCase):
    def test_joint_exclusion(self):
        data, spec = setup(dict(a=0, b=0), dict(a=1, b=-1))
        spec.update(gain=[1, 1], zero_N=[0, 0], shared_mode_N=dict(a=1, b=1))
        report = compare(data, spec)
        self.assertTrue(all(report["individual"].values()))
        self.assertFalse(report["compatible"])
        self.assertEqual(report["minimum_extra"]["exact_N"], "1")
        spec["shared_mode_N"]["b"] = -1
        self.assertEqual(compare(data, spec)["amplitude"], [1, 1])

    def test_holdout_cancellation(self):
        data, spec = setup(dict(a=0, b=1, c=2), dict(a=1, b=3))
        spec.update(shared_mode_N=dict(a=1, b=0, c=-1))
        report = compare(data, spec)
        self.assertEqual(report["held_out_N"]["c"], [5, 5])
        self.assertEqual(report["gain"], [1, 2])
        self.assertEqual(report["amplitude"], [-1, 0])

    def test_no_mode_equivalence(self):
        for y in [-2, 0, 1, 4]:
            data, spec = setup(dict(a=-1, b=2, c=3), dict(a=y, b=1))
            a = compare(data, spec)
            b = compare(data, dict(spec, shared_mode_N=dict.fromkeys(data, 0)))
            self.assertEqual(a["minimum_extra"]["exact_N"], b["minimum_extra"]["exact_N"])
            for key in ("compatible", "gain", "zero_N", "held_out_N"):
                self.assertEqual(a.get(key), b.get(key))

    def test_interior_amplitude(self):
        data, spec = setup(dict(a=1, b=2, c=4), dict(a=2, b=3))
        spec.update(gain=[1, 1], zero_N=[0, 0], shared_mode_N=dict(a=3, b=3, c=-6))
        report = compare(data, spec)
        self.assertEqual(Q(report["witness"]["amplitude"]), Q(1, 3))
        self.assertEqual(report["held_out_N"]["c"], [2, 2])

    def test_invalid_mode(self):
        data, spec = setup(dict(a=0), dict(a=0))
        for mode in ({}, [], dict(a=True), dict(a=float("inf")), dict(a=0, b=0)):
            with self.assertRaises(ValueError):
                compare(data, dict(spec, shared_mode_N=mode))

    def test_margin_vs_lp(self):
        import random
        from scipy.optimize import linprog
        rng = random.Random(117)
        for _ in range(12):
            keys = "abcd"
            def draws():
                return {k: rng.randrange(-6, 7) for k in keys}
            f, y, mode = draws(), draws(), draws()
            data, spec = setup(f, y)
            spec.update(shared_mode_N=mode)
            rows, rhs = [], []
            for k in keys:
                for sign in (1, -1):
                    rows.append([sign*y[k], -sign*mode[k], -sign, -1])
                    rhs.append(sign*f[k])
            rows.extend([[-2, 0, 1, 0], [-2, 0, -1, 0]])
            ans = linprog([0, 0, 0, 1], A_ub=rows, b_ub=rhs+[0, 0],
                          bounds=[(.5, 2), (-1, 1), (None, None), (0, None)])
            self.assertTrue(ans.success)
            best = compare(data, spec)["minimum_extra"]
            e, g, z, s = map(Q, (best["exact_N"], best["gain"], best["zero_N"], best["amplitude"]))
            self.assertAlmostEqual(float(e), ans.fun, places=8)
            for k in keys:
                self.assertLessEqual(abs(y[k]-g*(f[k]+s*mode[k])-z), g*e)
