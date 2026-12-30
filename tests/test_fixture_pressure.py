import unittest

import numpy as np

from benchmarks.fixture_pressure import bracket
from benchmarks.fixture_transfer import SIZE


class PressureIntegral(unittest.TestCase):
    area = SIZE[0]*SIZE[1]/10
    x, y = np.meshgrid(np.linspace(0, 1, 3), np.linspace(0, 1, 5), indexing="ij")

    def test_uniform_and_wedge(self):
        for value in (-1., 0., 1.):
            result = bracket(self.x*0.+value, 4)
            self.assertAlmostEqual(result["lower_N"], self.area*1.e3*max(value, 0.))
            self.assertEqual(result["mixed_triangles"], 0)
        for grid in (self.x, self.y):
            result = bracket(grid-.5, 1)
            self.assertAlmostEqual(result["lower_N"], self.area*1.e3/8)
            self.assertEqual(result["mixed_triangles"], 0)
        with self.assertRaises(ValueError):
            bracket(self.x.T, 1)

    def test_missed_disk(self):
        # Every P2 node is open. A compressed disk lies inside the shoe.
        radius = .06
        grid = radius**2-(self.x-.23)**2-(self.y-.17)**2
        self.assertLess(grid.max(), 0.)
        force = self.area*1.e3*np.pi*radius**4/2
        low, high = 0., np.inf
        for depth in range(10):
            row = bracket(grid, depth)
            self.assertLessEqual(low, row["lower_N"])
            self.assertGreaterEqual(high, row["upper_N"])
            low, high = row["lower_N"], row["upper_N"]
            self.assertLessEqual(low, force)
            self.assertGreaterEqual(high, force)
        self.assertLess(high-low, .001*force)
