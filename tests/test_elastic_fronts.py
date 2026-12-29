import unittest

import numpy as np

from benchmarks.elastic_fronts import assess


class ElasticFrontTest(unittest.TestCase):
    def test_gauges_and_refinement(self):
        axis = np.linspace(0., .01, 9)
        first, marks = assess(axis)
        np.testing.assert_allclose(marks, [.004375, .006875])
        np.testing.assert_allclose(first["force_N"], [.14895543, 1.32066284, -6.50035552],
                                   atol=1.e-6)
        self.assertAlmostEqual(1.e6*first["tilt_y_rad"], 70.4995, places=3)
        second, marks = assess(np.sort(np.r_[axis, marks]))
        self.assertEqual(len(marks), 3)
        self.assertGreater(second["tilt_y_rad"], first["tilt_y_rad"])
        self.assertLess(abs(second["force_N"][2]), abs(first["force_N"][2]))
