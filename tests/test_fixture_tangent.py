import unittest

import numpy as np

from benchmarks.fixture_pressure import tangent
from benchmarks.fixture_transfer import SIZE
from benchmarks.fixture_cuts import quadrature


class CutTangent(unittest.TestCase):
    x, y = np.meshgrid(np.linspace(0, 1, 5), np.linspace(0, 1, 9), indexing="ij")
    area = SIZE[0]*SIZE[1]/10

    def test_partial_linear_force_and_moments(self):
        force, K = tangent((self.x-.5)*1.e-9)
        self.assertAlmostEqual(force.sum(), 1.e3*self.area/8)
        self.assertAlmostEqual(force @ self.x.ravel(), 5*force.sum()/6)
        self.assertAlmostEqual(force @ self.y.ravel(), force.sum()/2)
        self.assertAlmostEqual(K.sum()/1.e12, self.area/2)
        self.assertGreaterEqual(np.linalg.eigvalsh(K.toarray()).min(), -1.e-8)
        zero, matrix = tangent(-np.ones_like(self.x))
        self.assertEqual(matrix.nnz, 0)
        self.assertEqual(zero.sum(), 0.)

    def test_nonplanar_trace(self):
        rng = np.random.default_rng(42)
        grid = self.x-.4+.1*rng.normal(size=self.x.shape)
        direction = rng.normal(size=self.x.shape)
        force, K = tangent(grid*1.e-9, 32)
        _, _, point, weight = quadrature(grid, "P1", 2, 32)
        self.assertAlmostEqual(force.sum(), weight.sum(), 12)
        self.assertAlmostEqual(force @ self.y.ravel(), weight @ point[:, 1]/SIZE[1], 12)
        h = 1.e-5
        plus = tangent((grid+h*direction)*1.e-9, 32)[0]
        minus = tangent((grid-h*direction)*1.e-9, 32)[0]
        self.assertLess(np.linalg.norm((plus-minus)/(2*h)-K @ direction.ravel()*1.e-9),
                        1.e-7)

    def test_cut_dynamic_and_force_limit(self):
        from benchmarks.fixture_live import study, transient
        source = study("P1", trilinear=True, reverse_z=True, depth=0, cut_order=12,
                       include_temperature=True, heater_W=1.e-5)
        run = transient(source, 1, 6.e-6, density=2700., mass="consistent",
                        pressure_depth=7, alpha_per_s=100.)
        row = run["history"][-1]
        load = row["dynamic"]["stop_N"]
        self.assertLess(row["dynamic"]["residual_N"], run["tolerance_N"])
        self.assertAlmostEqual(row["reaction_N"], load, 12)
        self.assertLessEqual(row["pressure"]["lower_N"], load)
        self.assertGreaterEqual(row["pressure"]["upper_N"], load)
        initial = run["history"][0]["initial_contact"]
        self.assertLessEqual(initial["residual_N"], run["tolerance_N"])
        self.assertEqual(initial["tilt_nrad"], run["history"][0]["tilt_nrad"])
        failed_motion = transient(dict(source, dynamic_tolerance_N=1.e-30), 1, 6.e-6,
                                  density=2700., mass="consistent", alpha_per_s=100.)
        self.assertEqual(failed_motion["failed_step"], 1)
        self.assertEqual(failed_motion["history"][0]["initial_contact"], initial)
        failed_start = transient(dict(source, tolerance_N=1.e-30, dynamic_tolerance_N=1.e-11),
                                 1, 6.e-6, density=2700.)
        self.assertEqual(failed_start["failed_step"], 0)
        failed = study("P1", trilinear=True, depth=0, cut_order=6, tolerance_N=1.e-30)
        self.assertIn("unresolved", failed)
        self.assertEqual(failed["failed_iteration"], 1)
