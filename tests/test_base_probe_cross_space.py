import unittest

import numpy as np

from benchmarks.base_probe_cross_drive import contributions
from benchmarks.base_probe_cross_space import study


class CrossSpace(unittest.TestCase):
    def test_direct_change_with_frozen_witness(self):
        data = study(1, 2, angle_deg=30., counts=[5], limit_m=0.)
        self.assertIsNone(data["first_combined_pass"])
        _, low = contributions(1, 30., 480.)
        _, high = contributions(2, 30., 480.)
        for row in data["trials"]:
            n = row["count"]
            actual = low[:n].sum(axis=0)-high.sum(axis=0)
            w = row["window_index"]
            direct = actual[w] @ row["drive_coefficients"]
            np.testing.assert_allclose(row["combined_m"], direct, rtol=0., atol=1e-18)
            np.testing.assert_allclose(np.add(row["tail_m"], row["space_m"]), direct,
                                       rtol=0., atol=1e-18)
            self.assertAlmostEqual(np.linalg.norm(direct), row["worst_m"], delta=1e-18)

    def test_unresolved_cut(self):
        data = study(1, 2, modulus_Pa=0., counts=[1])
        self.assertIn("unresolved", data["trials"][0])
        with self.assertRaises(ValueError):
            study(2, 2)
