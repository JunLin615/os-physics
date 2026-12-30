import unittest

import numpy as np

from benchmarks.stop_paths import exact_order, study
from benchmarks.stop_hidden import setup


class Order(unittest.TestCase):
    def test_adjacent(self):
        x = 24.e-9
        row = exact_order(np.array([x, np.nextafter(x, 0.)]), np.zeros((2, 2)), np.ones(2))
        first, second = row["pieces"]
        self.assertEqual(first["active"], [0])
        self.assertEqual(second["active"], [0, 1])
        self.assertGreater(first["width_s"], 0)
        self.assertGreater(first["impulse_N_s"], 0)
        self.assertAlmostEqual(row["impulse_N_s"]/64.e-9, 1.)

    def test_uniform(self):
        _, ref = setup(1)
        row = study(load_N=0., exact=True)
        self.assertAlmostEqual(row["impulse_N_s"], ref["impulse_N_s"], places=11)

    def test_coupled(self):
        row = study(exact=True)
        self.assertAlmostEqual(row["impulse_N_s"], study()["impulse_N_s"], places=14)
        self.assertEqual(row["pieces"][-1]["active"], list(range(12)))
