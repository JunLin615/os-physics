import unittest

import numpy as np
from scipy.sparse import csr_matrix

from benchmarks.fixture_impulse_heat import frozen_history


class Propagation(unittest.TestCase):
    def step(self, previous, dt):
        grid = np.ones((3, 5))
        return frozen_history(dict(dual_sqrt_JK=.25), previous, -grid, -grid, 8*grid, dt,
                              np.array([1.]), [0], csr_matrix([[1.]]), "lumped")

    def test_hidden_pulse(self):
        first = self.step(None, 1.)
        self.assertEqual(first["peak_upper_nm"], 3.)
        self.assertEqual(first["propagation"], 1.)
        self.assertEqual(first["max_station_K"], .25)
        second = self.step(first, 1.)
        self.assertEqual(second["max_station_K"], .5)

    def test_growth_and_failure(self):
        result = self.step(self.step(None, 1.), 100.)
        self.assertGreater(result["propagation"], 1.)
        self.assertAlmostEqual(result["max_station_K"], .25*result["earlier_ratio_upper"])
        self.assertIn("unresolved", self.step(dict(unresolved="bad"), 1.))
