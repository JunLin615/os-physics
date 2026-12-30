from importlib.util import find_spec
import unittest

import numpy as np

from benchmarks.base_factor import Elastic, sensors, study
from benchmarks.base_hex import _axis_mean
from benchmarks.base_matrix import real, tensor


class FactorCheck(unittest.TestCase):
    def test_dense_equivalent(self):
        with self.assertRaises(ValueError):
            Elastic(0)
        for n in (1, 2):
            op = Elastic(n)
            _, k, f, w, inv = tensor(n)
            v = np.random.default_rng(42).normal(size=len(w)).astype(real)
            np.testing.assert_allclose(op @ v, inv @ (k @ v), rtol=1e-11, atol=1e-8)
            np.testing.assert_allclose(op.base, inv @ f, atol=1e-13)
            np.testing.assert_allclose(sensors(n)[1][0], w, atol=1e-14)

    def test_off_grid(self):
        rows, weights = sensors(3)
        grid = np.linspace(0., .1, 4)
        for row, w in zip(rows.values(), weights):
            a, b, c, d = row["active_m"]
            expected = 5*np.outer(_axis_mean(grid, a, b), _axis_mean(grid, c, d))
            np.testing.assert_allclose(w[-49:].reshape(7, 7), expected, atol=1e-14)

    @unittest.skipUnless(find_spec("skfem") and np.finfo(real).nmant > 52,
                         "requires scikit-fem and extended precision")
    def test_joint_trace(self):
        report = study(1)
        rows = report["sensors"]
        self.assertAlmostEqual(rows["half"]["coverage"], .5)
        for key in ("minimum", "maximum"):
            self.assertLess(abs(rows["full"][key]["dop853_minus_taylor_rad"]), 1e-15)
            self.assertLess(max(abs(row[key]["step_change_rad"]) for row in rows.values()), 1e-18)
            self.assertEqual(rows["center"][key]["minus_center_rad"], 0.)
        self.assertNotEqual(rows["full"]["nominal"]["reading_rad"],
                            rows["full"]["maximum"]["reading_rad"])
