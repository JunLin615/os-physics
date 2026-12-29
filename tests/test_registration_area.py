import unittest
from unittest.mock import patch

import numpy as np
from scipy.sparse import diags

from benchmarks.registration_area import audit, integrate, rectangle


class AreaExposure(unittest.TestCase):
    def test_cut_piecewise_biquadratic(self):
        # Internal grid lines at 60 and 15 mm. A ramp squared on each axis
        # has a different second derivative across those lines.
        points, weights = rectangle([.044, .077, .004, .019], 2)
        x, y, z = points.T*1000
        self.assertAlmostEqual(weights.sum(), 1.)
        np.testing.assert_allclose(weights @ (points*1000), [60.5, 11.5, 20.])
        field = np.maximum(x-60., 0.)**2*np.maximum(15.-y, 0.)**2
        self.assertAlmostEqual(weights @ field, 17**3*11**3/(9*33*15))

    def test_shared_trajectory(self):
        params = diags([1., 2.]), diags([2.e8, 3.e8]), diags([1., 7.]), np.eye(2)*1.e8
        taps = np.array([np.eye(2), [[.2, .8], [.9, .1]], [[1., .3], [0., .4]]])
        args = np.array([[[.3, .4], [.7, .85]], [[.9, .94], [.87, .91]]]), 64, 8192.
        together = integrate(*params, taps, *args)
        separately = [integrate(*params, pair, *args) for pair in taps]
        np.testing.assert_allclose(together, separately, atol=1.e-12)

    def test_mixed_change(self):
        def system(n, *args):
            k = diags([1., 2., 3.])*1.e8
            load = np.array([[0., 0.], [1., 0.], [0., 1.]])*1.e8
            taps = np.eye(3)[1:]
            return diags(np.ones(3)), k, k, load, np.stack((n*taps, taps))

        with patch("benchmarks.registration_area.operators", system):
            rows = audit(levels=[1, 2], steps=[128], modes=1, center_us=100.)["rows"]
        np.testing.assert_allclose(rows[1]["mesh_sampling_interaction_nrad"], rows[0]["full_nrad"][1])
        np.testing.assert_allclose(rows[1]["projected_minus_full_nrad"], 0., atol=1.e-5)

    def test_inputs(self):
        for args in (dict(levels=[]), dict(levels=[2, 1]), dict(steps=[8, 8]), dict(modes=0)):
            with self.assertRaises(ValueError):
                audit(**args)
        with self.assertRaises(ValueError):
            rectangle([0, .04, .01, .031], 2)
