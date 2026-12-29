import unittest

import numpy as np

from os_physics.area_response import area_response
from benchmarks.registration_response import compare, fit


class AreaResponse(unittest.TestCase):
    def test_clipped_biquadratic_moment(self):
        # Only the upper right gain is active, so density is 4uv in local
        # coordinates. Each squared ramp begins on an interior cell edge.
        points, weights = area_response([1., 5., -3., 3.], [0., 2., 6.],
                                        [-4., 1., 2., 4.], [0., 0., 0., 1.])
        u, v = ((points-[1., -3.])/[4., 6.]).T
        self.assertAlmostEqual(weights.sum(), 1.)
        np.testing.assert_allclose([weights @ u, weights @ v], [2/3, 2/3])
        field = np.maximum(u-.25, 0.)**2*np.maximum(v-2/3, 0.)**2

        def moment(a):
            return (1-a)**4/2+2*a*(1-a)**3/3

        self.assertAlmostEqual(weights @ field, moment(.25)*moment(2/3), places=14)

    def test_centroid_and_scale(self):
        args = [0., 1., 0., 1.], [0., 1.], [0., .2, 1.]
        points, weights = area_response(*args, [1., 3., 0., 0.])
        np.testing.assert_allclose(weights @ points, [7/12, 1/3])
        np.testing.assert_allclose(weights, area_response(*args, [5e307, 1.5e308, 0., 0.])[1])
        for gains in ([0.]*4, [1., -1., 1., 1.], [1.], [np.inf]*4):
            with self.assertRaises(ValueError):
                area_response(*args, gains)
        for x in ([0., .9], [0., 1., .9], [0., np.nan, 1.]):
            with self.assertRaises(ValueError):
                area_response(args[0], x, args[2])

    def test_simplex_boundary_and_unresolved(self):
        gains, _ = fit(np.eye(4), np.array([.6, .5, .2, -.3]))
        np.testing.assert_allclose(gains, [.5, .4, .1, 0.])
        with self.assertRaises(ValueError):
            fit(np.ones((5, 4)), np.ones(5))

    def test_freeze_before_space_and_time_holdouts(self):
        rng = np.random.default_rng(4)
        values = rng.normal(size=(2, 2, 4, 2, 2, 2))
        gains = np.array([.1, .3, .4, .2])
        nominal, corrected = compare(values, gains)["fits"]
        np.testing.assert_allclose(corrected["normalized_corners"], gains)
        np.testing.assert_allclose(corrected["max_abs_nrad"], 0., atol=1e-14)
        for layout, time in [(1, 0), (0, 1), (1, 1)]:
            changed = values.copy()
            changed[layout, 1, :, time] += 2.
            new = compare(changed, gains)["fits"][0]
            self.assertEqual(new["normalized_corners"], nominal["normalized_corners"])
            delta = np.array(new["predicted_minus_truth_nrad"])-nominal["predicted_minus_truth_nrad"]
            expected = np.zeros_like(delta)
            expected[layout, time] = -2.
            np.testing.assert_allclose(delta, expected)
