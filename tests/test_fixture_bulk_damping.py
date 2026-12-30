import unittest

import numpy as np

from benchmarks.fixture_damping import fit, projected, study


class BulkLoss(unittest.TestCase):
    def test_nonproportional(self):
        # Total mass-normalized stiffness diag(4,16). Only bulk is damped.
        bulk = np.array([[1., .5], [.5, 8.]])
        omega = np.array([2., 4.])
        target = (0.1+0.05*np.diag(bulk))/(2*omega)
        row = projected(omega, bulk, [1, 2], target)
        self.assertAlmostEqual(row["alpha_per_s"], .1)
        self.assertAlmostEqual(row["beta_s"], .05)
        self.assertGreater(row["max_offdiagonal"], 0.)
        poles = np.array(row["reduced_poles_per_s"])
        self.assertTrue(np.all(poles[:, 0] < 0.))
        self.assertAlmostEqual(poles[:, 0].sum(), -.65)
        for a, b in poles:
            z = complex(a, b)
            pencil = np.diag(omega**2+z**2)+z*(.1*np.eye(2)+.05*bulk)
            self.assertLess(abs(np.linalg.det(pencil)), 1.e-10)

    def test_unsupported(self):
        bad = projected([2., 4.], np.diag([2., 2.]), [1, 2], [.1, .1])
        self.assertIn("unresolved", bad)
        bad = projected([2., 4.], np.diag([1., 2.]), [1, 2], [.1, .001])
        self.assertIn("unresolved", bad)
        with self.assertRaises(ValueError):
            projected([2., 4.], np.eye(2), [1, 1], [.1, .1])

    def test_loaded_fixture(self):
        run = study("P1", trilinear=True, include_temperature=True, cut_order=12, heater_W=1.e-5)
        row = fit(run, [1, 4], [.01, .02])
        np.testing.assert_allclose(np.array(row["projected_ratio"])[[0, 3]], [.01, .02])
        self.assertLess(max(row["relative_modal_residual"]), 1.e-7)
        self.assertLess(row["mass_orthogonality_error"], 1.e-9)
        self.assertLess(row["bulk_fraction"][0], .5)
        self.assertGreater(row["max_offdiagonal"], .001)
