import json
from pathlib import Path
import unittest
from unittest.mock import patch

from scipy.optimize import brentq

from os_physics import solve


class GapRange(unittest.TestCase):
    def setUp(self):
        path = Path(__file__).parents[1]/"examples/stop_gap_range.json"
        self.case = json.loads(path.read_text())
        self.job = self.case["experiments"]["axial"]

    def test_closed_form_patch(self):
        def gap(u):
            def residual(d):
                a = min(d/u, 1.)
                return 1.e4*u+5.e6*u*(1.-a)**3*(1.+a)/6-.1
            return brentq(residual, *self.case["gap_m"], xtol=1.e-18)
        left, right = map(gap, self.job["observed_m"]["extension"])
        out = solve(dict(self.case, depth=9))
        (a, b), = out["possible_m"]
        self.assertLessEqual(a, left)
        self.assertGreaterEqual(b, right)
        self.assertTrue(out["inside_m"])
        for lo, hi in out["inside_m"]:
            self.assertLessEqual(left, lo)
            self.assertGreaterEqual(right, hi)
        self.assertEqual(self.job["structure"]["stops"][0]["gap_m"], 9.e-6)

    def test_conflict(self):
        self.case["experiments"]["second"] = dict(self.job, observed_m={"extension": [-2., -1.]})
        self.assertEqual(solve(self.case)["possible_m"], [])

    def test_unresolved(self):
        with patch("os_physics.solid.solve", side_effect=ArithmeticError("failed")):
            out = solve(dict(self.case, depth=1))
        self.assertEqual(out["possible_m"], [self.case["gap_m"]])
        self.assertEqual(out["inside_m"], [])

    def test_inputs(self):
        for change in (dict(depth=True), dict(source=""), dict(gap_m=[1., 0.]),
                       dict(gap_m=[0., float("inf")])):
            with self.assertRaises(ValueError):
                solve(dict(self.case, **change))
        self.job["stop"] = -1
        with self.assertRaises(ValueError):
            solve(self.case)
