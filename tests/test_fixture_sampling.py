import unittest

import numpy as np

from benchmarks.fixture_sampling import prolong, study
from benchmarks.fixture_flux import _tetra
from benchmarks.fixture_transfer import SIZE


class FixtureSampling(unittest.TestCase):
    def test_hat(self):
        # Piecewise trilinear nodal tent, including a kink at x = 10 mm.
        coarse, fine = (2, 1, 1), (6, 2, 4)
        field = np.zeros(12)
        field[4] = 1.
        x, y, z = (_tetra(fine, 3)[0]/SIZE).T
        expected = (1-abs(2*x-1))*y*(1-z)
        np.testing.assert_allclose(prolong(coarse, field, fine), expected, atol=1e-15)
        with self.assertRaises(ValueError):
            prolong(coarse, field, (3, 2, 2))

    def test_frozen(self):
        result = study(plane=1, layers=1, thermal_layers=2)
        base, held, direct = result["rows"]
        self.assertEqual(held["mechanical"], (10, 2, 2))
        self.assertEqual(direct["mechanical"], held["mechanical"])
        self.assertAlmostEqual(base["mean_delta_K"], held["mean_delta_K"], places=14)
        self.assertGreater(result["max_resampling_K"], 1e-6)
        self.assertGreater(abs(held["tilt_nrad"]-direct["tilt_nrad"]), 1e-5)
        for row in result["rows"]:
            path = row["path"]
            start, end = np.array(path["endpoints_m"])
            n = (end-start)/np.linalg.norm(end-start)
            self.assertAlmostEqual(n @ path["mean_stress_Pa"] @ n, path["mean_normal_Pa"])
