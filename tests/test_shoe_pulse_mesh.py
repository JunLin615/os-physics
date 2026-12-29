from unittest.mock import patch
import unittest

import numpy as np

from benchmarks.shoe_pulse_mesh import compare, follow


def rates(rise, bath):
    rate = np.full_like(rise, -1000. if bath == 290 else 1000.)
    return rate, rate.sum(), 0.


@patch("benchmarks.shoe_face_rates.rates", return_value=rates)
class PulseMesh(unittest.TestCase):
    def test_failed_search_still_restarts_transferred_field(self, _):
        # Prescribe a uniform field to test the transport logic in isolation.
        coarse = dict(target=dict(upper=dict(end_K=[320.5]*8)))
        with patch("benchmarks.shoe_pulse_mesh.absolute",
                   side_effect=[coarse, RuntimeError("local solve failed")]):
            results = compare([300.]*8, [2], hold_s=.001)
        mesh = results[2]
        self.assertEqual(mesh["search_unresolved"], "local solve failed")
        branch = mesh["branches"]["upper"]
        self.assertIn("unresolved", branch["native"])
        field = branch["transferred"]
        self.assertEqual(field["return_status"], "witness_at_edges")
        self.assertEqual(field["end_K"], [320.5]*27)
        self.assertAlmostEqual(field["above_bath_m2"], 1e-4)
        self.assertGreater(field["substitution_J"], 1e-9)
        np.testing.assert_allclose(field["maxima_K"], [320.5, 319.5, 320.5, 319.5])

    def test_no_exposure_or_unresolved(self, _):
        cold = follow([300.]*8, 1, 5., .5, .001, "DOP853", 1e-9)
        self.assertEqual(cold["return_status"], "no_hot_time_on_interpolant")
        self.assertEqual(cold["substitution_J"], 0.)
        hot = follow([322.]*8, 1, 5., .5, .001, "DOP853", 1e-9)
        self.assertEqual(hot["return_status"], "unresolved")
        with patch("benchmarks.shoe_face_rates.rates", side_effect=RuntimeError("failure")):
            failed = follow([300.]*8, 1, 5., .5, .001, "DOP853", 1e-9)
        self.assertEqual(failed["return_status"], "unresolved")
        self.assertEqual(failed["pulse"]["unresolved"], "failure")

    def test_warm_hold_independent_of_unresolved_cold_tail(self, _):
        from benchmarks.shoe_pulse_mesh import classify
        row = dict(holds=[{}, dict(hot=dict(duration_s=[0., 0.])), {}],
                   final=dict(hot=dict(duration_s=[0., 1e-19])))
        self.assertEqual(classify(row, [319.]*4), "no_hot_time_during_warm_pulse")
        self.assertEqual(row["final"]["hot"]["duration_s"][1], 1e-19)
