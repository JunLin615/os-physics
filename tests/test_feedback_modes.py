import unittest

import numpy as np

from benchmarks.feedback_coherent import average
from benchmarks.feedback_precision import check


class Modes(unittest.TestCase):
    def test_signed_pattern(self):
        m = np.array([.5, .5])
        b = np.eye(3)[:2]
        same = average(m, np.zeros(2), np.ones(2), bary=b,
                       gain_modes=[[.3, -.3, 0]], integration_error=.01)
        self.assertEqual(same["gain_mode_radii"], [0.])
        self.assertAlmostEqual(same["field_radius"], .016)
        opposite = average(m, np.zeros(2), np.array([1., -1.]), bary=b,
                           gain_modes=[[.3, -.3, 0], [.1, .1, .1]])
        np.testing.assert_allclose(opposite["gain_mode_radii"], [.3, 0])
        self.assertIn("unresolved", opposite)
        for wrong in ([], [[1, 2]], [[1, 0, np.inf]]):
            with self.assertRaises(ValueError):
                average(m, np.zeros(2), np.ones(2), bary=b, gain_modes=wrong)

    def test_quarter_wave(self):
        # Quarter-wave n=2 layer, z shift lambda/8, so r=-0.6i.
        layer = dict(n=2., thickness_nm=75., dn_dK=0., expansion_per_K=0.)
        result = check([1.], [300.], [[0, 0, 75e-9]], layer, 300., 600., [0., -.6])
        self.assertLess(result["fixed_sample_error"], 1e-16)
