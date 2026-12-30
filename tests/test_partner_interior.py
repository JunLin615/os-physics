import unittest
from unittest.mock import patch

import numpy as np

from benchmarks.shoe_partner_interior import _between, _fixed_residuals, _motion, inspect, study


class InteriorBalance(unittest.TestCase):
    def test_unresolved_and_missing_midpoint(self):
        with self.assertRaises(ValueError):
            study(bins=3, repair=True)
        for bins, balanced, converged in ((1, True, True), (2, False, True),
                                          (2, True, False), (3, True, True)):
            with self.assertRaises(ValueError):
                inspect(dict(bins=bins, require_balance=balanced, converged=converged), {}, True)

    def test_interpolate_both_elastic_fields(self):
        def row(z):
            return dict(shape=[1]*3, yz_m=[], structure=dict(displacement_m=[[z]*3]*8),
                        platen=dict(layers=1, face_m=[[2*z]*3]*4))
        point = _between(row(1.), row(3.), .25)
        np.testing.assert_array_equal(point["structure"]["displacement_m"], np.full((8, 3), 1.5))
        np.testing.assert_array_equal(point["platen"]["face_m"], np.full((4, 3), 3.))

    def test_independent_prefixes(self):
        calls = []

        def motion(phases, shoe, sheet, seed, tol, rule, alpha, level):
            calls.append((phases, shoe[:, 0].tolist(), sheet[:, 0].tolist(), level))
            return [dict(row, iterations=0, residual_N=[0.], force_N=[0.]*3,
                         structure=dict(row["structure"], residual_N=0.),
                         platen=dict(row["platen"], residual_N=0.),
                         partner=dict(resident=dict(points=1))) for row in seed]

        def leg(a, b):
            return dict(shoe_K=[b]*8, platen_K=[-b]*4,
                        bins=[dict(end_K=[t]*8+[-t]*4) for t in (a, b)])

        rows = [dict(shape=[1]*3, yz_m=[], structure=dict(displacement_m=[[t]*3]*8),
                     platen=dict(face_m=[[-t]*3]*4)) for t in (0., 1., 0.)]
        result = dict(bins=2, require_balance=True, converged=True, reentry="carried",
                      alpha_per_K=1e-5, tolerance_N=1e-10)
        with patch("benchmarks.shoe_partner_interior._motion", side_effect=motion):
            samples = inspect(result, dict(rows=rows, legs=[leg(1., 4.), leg(7., 8.)]), True)
        self.assertEqual([s["leg"] for s in samples if "corrected" in s], [1, 2])
        self.assertEqual(calls[0], ([0., .5], [0., 1.], [0., -1.], 0))
        self.assertEqual(calls[1], ([0., .5], [0., 2.], [0., -2.], 0))
        self.assertEqual(calls[7], ([0., 1., .5], [0., 4., 7.], [0., -4., -7.], 0))
        self.assertEqual(calls[-1], ([0., 1., 0.], [0., 4., 8.], [0., -4., -8.], 1))

    def test_force_replay_keeps_seed(self):
        phases = [0., .5]
        shoe = np.zeros((2, 8))
        plate = np.zeros((2, 4))
        tol = np.finfo(float).max
        rows = _motion(phases, shoe, plate, None, tol, "carried", 1e-5)
        warm = _motion(phases, shoe+.001, plate+.001, rows, tol, "carried", 1e-5)
        defects = _fixed_residuals(rows, warm)
        self.assertGreater(defects[-1], 1e-6)
        self.assertNotEqual(defects[-1], rows[-1]["residual_N"][0])
        self.assertEqual(warm[-1]["rock_rad"], 0.)
        np.testing.assert_array_equal(rows[-1]["force_N"], warm[-1]["force_N"])
