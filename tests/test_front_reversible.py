import unittest

import numpy as np

from benchmarks.front_reversible import compare, stress_heat


class ReversibleHeat(unittest.TestCase):
    def test_prescribed_edges(self):
        # One y cell prescribes every vertex. Axial strain stays zero.
        # sigma_xx = -E alpha (T-300), so the omitted term per kelvin
        # relative to constant-stress storage is -E alpha^2 T / c_sigma.
        row = compare(1, 2, 0)
        ratio = row["missing_input_J"]/row["bath_J"]
        self.assertGreater(ratio, 70e9*(2e-5)**2*300/1e6)
        self.assertLess(ratio, 70e9*(2e-5)**2*310/1e6)
        self.assertAlmostEqual(row["missing_input_J"], row["absolute_cell_sum_J"])

    def test_direction_and_free_expansion(self):
        t = np.array([[300.], [304.]])
        s = np.array([[0.], [-2e6]])
        self.assertAlmostEqual(stress_heat(1e-6, t, s).item(), -.01208)
        self.assertAlmostEqual(stress_heat(1e-6, t[::-1], s[::-1]).item(), .01208)
        self.assertEqual(stress_heat(1e-6, t, s*0).item(), 0.)
