import unittest
from unittest.mock import patch

import numpy as np

from benchmarks.fixture_hex import Fixture, _thermal_basis
from benchmarks.fixture_projection import study


class ThermalProjection(unittest.TestCase):
    def test_face_load_and_moments(self):
        # A unit load at a face center shares equally between its corners.
        grid = np.arange(5*3*3).reshape(5, 3, 3)
        load = np.zeros(grid.size)
        load[grid[3, 1, 0]] = 1.
        lift, top = _thermal_basis(grid.shape, (1, 1, 2))
        projected = (lift.T @ load).reshape(3, 2, 3)
        target = np.zeros_like(projected)
        target[1:, :, 0] = .25
        np.testing.assert_array_equal(projected, target)
        np.testing.assert_array_equal(top, np.arange(2, 18, 3))
        for coordinate in np.indices(grid.shape):
            coarse = coordinate[::2, ::2, :]
            np.testing.assert_array_equal(lift @ coarse.ravel(), coordinate.ravel())

    def test_analytic_conduction_and_balance(self):
        for degrees in ((1, 1, 1), (2, 2, 1), (1, 1, 2)):
            model = Fixture(thermal_orders=degrees)
            row = model.solve(gap_nm=1000., bath_K=299.)
            self.assertAlmostEqual(row["total_W"], .4, places=10)
            self.assertAlmostEqual(row["shoe_W"], .04, places=10)
            self.assertLess(abs(row["balance_W"]), 1e-10)
            coupled = model.solve(gap_nm=17.21, curve_order=12)
            self.assertGreater(coupled["compression_N"], 0.)
            self.assertLess(abs(coupled["balance_W"]), 1e-10)

    def test_failed_runs_leave_partial_contrasts(self):
        with patch("benchmarks.fixture_projection.brick", side_effect=[
                dict(tilt_rad=2e-9), ArithmeticError("cut"), dict(tilt_rad=3e-9),
                dict(tilt_rad=1e-9)]), patch(
                    "benchmarks.fixture_projection.summarize", side_effect=ValueError("tet")):
            result = study(tetra=True, limit_nrad=1.)
        self.assertEqual(result["rows"][1]["unresolved"], "cut")
        self.assertEqual(result["rows"][0]["margin_nrad"], -1.)
        self.assertEqual(result["thermal_effects_nrad"],
                         dict(base=2., p=1., z=None, pz=None))
        self.assertIsNone(result["Q1_brick_minus_P1_tet_nrad"])

    def test_invalid(self):
        for orders in ((1, 2), (True, 1, 2), (3, 2, 2)):
            with self.assertRaises(ValueError):
                Fixture(thermal_orders=orders)
        with self.assertRaises(ValueError):
            study(limit_nrad=float("nan"))
