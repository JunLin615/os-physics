from fractions import Fraction as Q
import json
from pathlib import Path
import unittest

import mpmath as mp

from os_physics import solve
from os_physics._mode_residual import _dual, _factor, _root


class ModeResidual(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/thermal_modes.json").read_text())

    def test_exact_recovery(self):
        refs = self.case["mode_references"]
        refs["check"] = dict(weights=[1, 0, -1], shared_history=True, rates_per_s=[.5, 1, 0])
        result = solve(self.case)["mode_references"]
        for x, y in zip(result["check"], result["contrast"]):
            self.assertEqual(x["end_error_upper_J"], 0)
            self.assertEqual(x["integral_error_upper_J_s"], 0)
            self.assertEqual(x["end_range_J"], y["end_range_J"])

    def test_matrix_exponential(self):
        # Non-diagonal capacity, bath leak then an exactly closed free hold.
        for s in self.case["segments"]:
            s.pop("support_s", None)
            s.pop("max_rate_per_s", None)
        self.case["segments"][0]["conductance_W_K"][0][0] += 2**-15
        self.case["mode_references"] = {"energy": dict(weights=[1]*3, rates_per_s=[0, .01, 0])}
        result = solve(self.case)["mode_references"]["energy"]
        with mp.workdps(70):
            C = mp.matrix(self.case["capacity_J_K"])
            T = mp.matrix(self.case["initial_rise_K"])
            for s, row in zip(self.case["segments"], result, strict=True):
                A = mp.zeros(6)
                A[:3, :3] = -C**-1*mp.matrix(s["conductance_W_K"])
                A[3:, :3] = mp.eye(3)
                v = mp.zeros(6, 1)
                v[:3, :] = T
                start = 0
                for stop, q in zip(s["offsets_s"]+[1], s["impulses_J"]+[[0]*3]):
                    v = mp.expm(A*(stop-start))*v
                    v[:3, :] = v[:3, :]+C**-1*mp.matrix(q)
                    start = stop
                T = v[:3, :]
                for key, value in (("end_range_J", sum(C*T)),
                                   ("integral_range_J_s", sum(C*v[3:, :]))):
                    a, b = row[key]
                    self.assertLessEqual(a, value)
                    self.assertGreaterEqual(b, value)
        self.assertGreater(result[0]["end_error_upper_J"], 0)
        self.assertEqual(result[-1]["residual_power_upper_W"], 0)
        self.assertGreater(result[-1]["integral_error_upper_J_s"], 0)

    def test_factor(self):
        factor = _factor([[2, 1], [1, 2]], 2, strict=True)
        self.assertEqual(_dual(factor, [1, 0]), _root(Q(2, 3)))
        self.assertGreaterEqual(_root(Q(2, 3))**2, Q(2, 3))
        for bad in ([[0, 1], [1, 2]], [[1, 2], [2, 1]], [[1, 1], [0, 1]]):
            with self.assertRaises(ValueError):
                _factor(bad, 2, strict=False)

    def test_contract(self):
        for rates in ([0], [0, -1, 0], [False]*3):
            self.case["mode_references"] = {"check": dict(weights=[1]*3, rates_per_s=rates)}
            with self.assertRaises(ValueError):
                solve(self.case)
