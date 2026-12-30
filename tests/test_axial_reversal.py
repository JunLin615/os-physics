import unittest

import numpy as np

from benchmarks.axial_defect import BETA, H
from benchmarks.axial_reversal import study, tip_deficit
from benchmarks.shoe_axial_flux import detached


class Reversal(unittest.TestCase):
    def test_switch(self):
        self.assertEqual(study(-.0001)["event"], "none")
        self.assertEqual(study(0)["event"], "touch")
        with self.assertRaises(ValueError):
            study(.001)
        for lag in (1e-4, 1e-6, 1e-10):
            r = study(lag)
            lo, hi = r["duration_s"]
            self.assertTrue(lag < lo <= hi < .0005)
            self.assertGreater(r["impulse_per_rod_N_s"][0], 0.)

    def test_independent_series_and_derivative(self):
        mean, face = detached(np.array([6.]))
        expected = 400*(mean[0]-300)
        a, b = study(0., 2)["common_gap_nm"]
        self.assertLess(a, expected)
        self.assertLess(expected, b)
        a, b = tip_deficit(6., 2)
        self.assertLess(a, 320-face[0])
        self.assertLess(320-face[0], b)
        # Infinitesimal late switching. Solve the full three-force tangent.
        tangent = H-400*BETA*mean[0]*np.eye(3)
        slopes = np.linalg.solve(tangent, np.full(3, 80*(320-face[0])))
        for lag in (1e-6, 1e-8):
            r = study(lag)
            duration = lag*(1+(320-face[0])/(face[0]-290))
            for name, reference in (("duration_s", duration), ("peak_per_rod_N", slopes*lag),
                                    ("impulse_per_rod_N_s", slopes*lag*duration/2)):
                lo, hi = r[name]
                self.assertTrue(np.all((lo < reference) & (reference < hi)))
