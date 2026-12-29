from unittest import TestCase

import numpy as np

from benchmarks.stop_strip import strip
from os_physics import solve
from os_physics._stops import _coverage, _rule


class NarrowContact(TestCase):
    def test_hidden_strip(self):
        for order in (1,2):
            missed = solve(strip(0,order))["stop_resultants"][0]
            self.assertEqual(missed["normal_force_N"],0.)
            self.assertAlmostEqual(missed["compression_ceiling_m"],4e-7,places=16)
            refined = solve(strip(4,order))["stop_resultants"][0]
            low,high = refined["active_area_range_m2"]
            self.assertLessEqual(low,4e-6)
            self.assertGreaterEqual(high,4e-6)
            self.assertLess(high,missed["active_area_range_m2"][1]/10)
            self.assertAlmostEqual(refined["normal_force_N"],-4.,delta=.06)
            self.assertAlmostEqual(refined["moment_Nm"][2],4*(.01-.0004/3),delta=.0006)
            self.assertAlmostEqual(refined["energy_J"],4*4e-7/3,delta=1e-8)

    def test_interior_peak(self):
        # Positive at centroid but negative at every quadrature point and corner.
        values = np.array([.01-sum((L-1/3)**2) for L,_ in _rule()])
        self.assertLess(max(values),0)
        result = _coverage(values,np.ones(6))
        self.assertEqual(result["active_area_range_m2"],[0,6])
        self.assertGreater(result["compression_ceiling_m"],.01)
        with self.assertRaisesRegex(ValueError,"subdivisions"):
            solve(strip(-1))
