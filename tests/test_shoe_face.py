import unittest

import numpy as np

from benchmarks.shoe_face import equations, study
from benchmarks.shoe_free import equations as tied


class ShoeFace(unittest.TestCase):
    def test_project_back_to_planes(self):
        nodal = equations()
        planes = tied()
        for rise in ([0., 0.], [.5, 11.], [1., 17.]):
            residual, inward, area = nodal(np.tile(rise, 4), 1.5)
            pair, _, force, contact = planes(np.asarray(rise), 1.5)
            np.testing.assert_allclose(residual.reshape(4, 2).sum(axis=0), pair, atol=1e-11)
            self.assertAlmostEqual(sum(inward), .01*force*(20-rise[1]), places=10)
            self.assertAlmostEqual(area, contact, places=12)

    def test_three_states(self):
        cold, partial, full = study()["trials"]
        self.assertEqual(cold["area_m2"], 0.)
        self.assertAlmostEqual(partial["area_m2"], 7.940305827e-5, places=12)
        self.assertGreater(np.ptp(partial["end_K"][1::2]), 11.)
        self.assertAlmostEqual(full["area_m2"], 1e-4, places=12)
        self.assertAlmostEqual(full["above_bath_K"], .82231394, places=7)
        for row in (cold, partial, full):
            self.assertNotIn("unresolved", row)
            np.testing.assert_allclose(row["production_K"], row["end_K"], atol=1e-8, rtol=0)
            self.assertLess(abs(row["imbalance_J"]), 1e-9)
            self.assertLess(max(map(abs, row["residual_J"])), 1e-9)

    def test_unresolved_trials(self):
        for row in study(1.5)["trials"][1:]:
            self.assertIn("unresolved", row)
            self.assertNotIn("production_K", row)
        with self.assertRaises(ValueError):
            study(0.)
