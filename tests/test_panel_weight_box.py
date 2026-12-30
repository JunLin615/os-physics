from fractions import Fraction as F
import unittest
from unittest.mock import patch

from benchmarks.panel_weight_box import column_cost, delay, study
from test_panel_axis_response import pulses


class WeightBox(unittest.TestCase):
    def test_delay_covers_all_quadratic_mixtures(self):
        d = F(1, 16)
        # f'' = 9/(8*(1-2d)) saturates the Taylor bound at equal weights.
        factor = F(9, 16)/(1-2*d)
        for k in range(17):
            w = F(k, 16)
            moment = w*(2*(1-w)*d)**2+(1-w)*(2*w*d)**2
            self.assertLessEqual(moment*factor, delay(1, d))
            self.assertEqual(moment*factor == delay(1, d), k == 8)
        self.assertEqual(delay(1, 0), 0)
        for bad in (-1, .5):
            with self.assertRaises(ValueError):
                delay(1, bad)

    @patch("benchmarks.panel_weight_box.rebuild")
    def test_asymmetric_chords_and_first_moment(self, rebuild):
        fit = dict(lag_s=1., depth_contrast=.51)
        def values(row):
            h = F(row["lag_s"])-1
            return dict(x=[1+4*h, 2-h, 10+h**3])
        rebuild.side_effect = values
        # For 4 knots on each side, max |ij(j-i)|, i+j <= 6, is 16.
        row = column_cost(fit, F(1, 8), 4)
        self.assertEqual(row["peak"], F(16, 16**3))
        self.assertEqual(column_cost(fit, 0., 1)["cost"], 0)
        with self.assertRaises(ValueError):
            column_cost(fit, .01, 0)

    @patch("benchmarks.panel_weight_box.clock")
    @patch("benchmarks.panel_weight_box.rebuild", return_value={"x": [0, 1, 2]})
    def test_refinement_keeps_unresolved(self, rebuild, clock):
        clock.return_value = dict(remaining_K=[1.e-6]*2,
                                  nominal=dict(pulse_support=[(.1, 0, 1, "1/4")]))
        record = pulses()[0]
        a, b = [study(record, cells=n) for n in (1, 8)]
        self.assertFalse(a["conditionally_separated"])
        self.assertGreater(b["remaining_K"][0], a["remaining_K"][1])
        rebuild.side_effect = ArithmeticError("missing response")
        self.assertIn("unresolved", study(record))
