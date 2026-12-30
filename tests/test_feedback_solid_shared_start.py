import unittest

import numpy as np

from benchmarks.feedback_solid_shared_start import L, seed, study


class SharedStart(unittest.TestCase):
    def test_common_physical_field(self):
        nodes = L*np.array([[0., 1., 0.], [1., 0., 0.], [.5, .5, .5], [0., 0., 1.]])
        np.testing.assert_allclose(seed(nodes, 11., 2.), [9., 13., 5.5, 0.])
        np.testing.assert_allclose(seed(nodes, 11., -2.), seed(nodes[:, [1, 0, 2]], 11., 2.))
        with self.assertRaises(ValueError):
            seed(nodes, 59., 2.)

    def test_reflection_without_static_candidates(self):
        result = study(n=2, depth=1, starts=(), duration=1e-6)
        self.assertLess(result["reflection_gap_K"], 1e-8)
        for path in result["paths"]:
            self.assertIn("selection_unresolved", path)
            self.assertGreater(path["odd_norm_K"][-1], 0.)
            self.assertAlmostEqual(path["times_s"][-1], 1e-6)
            self.assertEqual(path["matches"], [])
