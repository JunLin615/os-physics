from fractions import Fraction as F
import unittest
from unittest.mock import patch

from benchmarks.panel_axis_response import coefficients, contrast, study
from benchmarks.panel_transform import invert
from benchmarks.panel_volume import step
from test_panel_calibration_grid import inputs


def pulses():
    records = inputs()
    for r in records:
        r["pulse"] = dict(times_s=[.01, .055, .1], models=["a", "b"], jump_s=[[.0075, .01]]*2,
                          off_s=.05, jitter_s=r["jitter_s"], lag_drift_s=1e-5,
                          cap=0., relative=0., allowance_K=.00025)
    return records


class PulseAxes(unittest.TestCase):
    @patch("benchmarks.panel_axis_response.kernel")
    def test_constant_slope(self, kernel):
        kernel.return_value = lambda fit, age: age*2
        t = dict(lag_s=.003, jump_s=1, cutoff_s=3)
        self.assertEqual(list(coefficients({}, t, [.5, 1, 2, 4], None)),
                         [(1, 0), (2, 0), (2, 2), (2, 4)])

    def test_two_inversions_of_each_heat_model(self):
        timing = dict(lag_s=.003, jump_s=.009, cutoff_s=.05)
        for grid in (dict(ny=4, nz=4), dict(q2=[2, 3, 4], cells=8)):
            fit = dict(grid, wire_J_K=.002, depth_contrast=.51)
            left, right = [list(coefficients(fit, timing, [.01, .055, .1], inverse))
                           for inverse in (step, invert)]
            for a, b in zip(left, right, strict=True):
                for x, y in zip(a, b, strict=True):
                    self.assertGreater(x, 0)
                    self.assertAlmostEqual(float(x-y), 0, delta=2e-9)

    def test_project_after_subtraction(self):
        values = {"a": dict(terms=[(1, 3)]), "b": dict(terms=[(3, 1)])}
        gains = [(F(1, 2), F(1, 2)), (F(3, 2), F(3, 2))]
        self.assertEqual(contrast(values, gains, ["a"], ["b"])["change_K"], [[0, 0]])

    @patch("benchmarks.panel_axis_response.kernel")
    def test_crossed_terms_and_failure(self, kernel):
        def build(fit, inverse):
            if fit.get("cells") == 512 and inverse is step:
                raise ArithmeticError("unresolved wire")
            slope = sum(fit["q2"]) if "q2" in fit else fit["ny"]*fit["nz"]
            return lambda f, age: age*slope*(2 if inverse is step else 1)
        kernel.side_effect = build
        first, second = study(pulses(), [24, 60, 24])["hypotheses"]
        for row in first, second:
            effects = row["effects"]
            self.assertEqual(len(row["failures"]), 1)
            self.assertIn("unresolved", effects["wire"]["interaction"])
            self.assertAlmostEqual(effects["modal_interaction"]["euler"]["change_K"][0][0],
                                   16*8*.01)
            self.assertAlmostEqual(effects["q2_y"]["interaction"]["change_K"][2][1],
                                   20*row["timing"]["cutoff_s"])
        with self.assertRaises(ValueError):
            study(pulses(), [24, 60, 19])
