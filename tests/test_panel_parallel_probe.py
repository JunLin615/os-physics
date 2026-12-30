from fractions import Fraction as F
import unittest
from unittest.mock import patch

from benchmarks.panel_parallel_probe import average, envelope, parallel, study
from test_panel_axis_response import pulses


class ParallelProbe(unittest.TestCase):
    def test_exact_mean(self):
        self.assertEqual(average([1., 2.], [2., 4.]), [F(3, 2), 3])
        with self.assertRaises(ValueError):
            average([0.], [])

    def test_one_spacing_for_both_experiments(self):
        record = pulses()[0]
        record["pulse"]["times_s"] = [.02, .06, .1]
        for fit in record["fits"]:
            fit.update(ny=4, nz=4)
        _, rows = parallel(record, .001, True)
        self.assertEqual(len(rows), 4)
        for row in rows:
            self.assertEqual(row["calibration_lags_s"], [.002, .004])
            for first, second in zip(row["calibration_lags_s"], row["pulse_lags_s"]):
                self.assertAlmostEqual(second-first, .00001*(1-2*row["hypothesis"]))
            self.assertEqual(len(row["terms"]), 3)
        with self.assertRaises(ValueError):
            study(record, .003)

    @patch("benchmarks.panel_parallel_probe.clock")
    @patch("benchmarks.panel_parallel_probe.rebuild", return_value={"t": [1., 2.]})
    @patch("benchmarks.panel_parallel_probe._mixed_table", return_value={"t": [1., 2.]})
    def test_column_and_pulse_debits(self, mixed, rebuild, clock):
        record = pulses()[0]
        clock.return_value = dict(remaining_K=[1.e-6]*2,
                                  nominal=dict(pulse_support=[(.1, 0, 1, "1/4")]))
        zero = envelope(record, 0.)
        self.assertEqual(zero["remaining_K"], [1.e-6]*2)
        result = envelope(record, 9.8e-6)
        self.assertGreater(result["pulse_cost_K"][0], 0)
        self.assertGreater(result["calibration_cost_K"][0], 0)
        self.assertFalse(result["conditionally_separated"])
        mixed.side_effect = ArithmeticError("unresolved column")
        self.assertIn("unresolved", envelope(record))
        with self.assertRaises(ValueError):
            envelope(record, .003)
