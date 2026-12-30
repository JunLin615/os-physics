from fractions import Fraction as F
import unittest
from unittest.mock import patch

from benchmarks.panel_clock_envelope import knots, study, transport
from test_panel_axis_response import pulses


class ClockEnvelope(unittest.TestCase):
    def test_endpoints(self):
        self.assertEqual(knots(1, 3, 2), [1, 2, 3])
        with self.assertRaises(ValueError):
            knots(1, 3, 0)

    @patch("benchmarks.panel_clock_envelope.kernel")
    def test_signed_shift_and_correlated_cancellation(self, kernel):
        record = pulses()[0]
        record["pulse"]["times_s"] = [.055, .1]
        # A unit slope pulse with equal gains depends only on the cutoff.
        kernel.return_value = lambda fit, age: age
        row = dict(hypothesis=0, terms=[(0, F(.05))]*2)
        loss, report = transport(record, row, [F(1), F(-1)], 2, 8, 0., 0.)
        self.assertAlmostEqual(report["corner_change_K"][0], 0., delta=1e-15)
        loss, report = transport(record, row, [F(1), F(1)], 2, 8, 0., 0.)
        self.assertAlmostEqual(report["corner_change_K"][0], -18e-6)
        self.assertLess(loss, -18e-6)

    @patch("benchmarks.panel_clock_envelope.kernel")
    @patch("benchmarks.panel_clock_envelope.models")
    def test_signed_dual_bound(self, models, kernel):
        record = pulses()[0]
        record.update(observations_K={"a": 0}, allowance_K=.00025)
        record["pulse"].update(times_s=[.1], allowance_K=.00025)
        models.return_value = {}, [dict(hypothesis=i, terms=[(i*F(1, 1000), 0)],
                                        table={"a": [0, 0, 0]}) for i in range(2)]
        kernel.return_value = lambda fit, age: F(age)/50 if fit["depth_contrast"] < .5 else 0
        exact = study(record, step_K=0, calibration_K=0, spill=0.)
        self.assertTrue(exact["conditionally_separated"])
        # Even the earliest stop produces a 0.049991/50 rise in K.
        self.assertLess(exact["remaining_K"][1], .049991/100-.00015-.00025)
        self.assertAlmostEqual(exact["sample_cost_K"][0], 5e-8*2000/41)
        self.assertFalse(study(record, sample_s=1.e-5)["conditionally_separated"])
        self.assertFalse(study(record, step_K=.001)["conditionally_separated"])
        kernel.side_effect = ArithmeticError("unresolved")
        self.assertIn("unresolved", study(record))
