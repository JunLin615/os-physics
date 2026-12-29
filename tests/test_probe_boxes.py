import unittest
import numpy as np

from benchmarks.auxiliary_probe import readings, reference
from benchmarks.probe_boxes import bound, centers, study
from os_physics.probe_coverage import predict


class ContinuousLoading(unittest.TestCase):
    def test_center_and_corner(self):
        y = centers(1, .4, .2)[0]
        np.testing.assert_allclose(y[:2], reference(3.), atol=1e-10, rtol=0)
        for c, g in ((.4, .2), (.1, .05)):
            y = centers(4, c, g)[-1]
            for coast, index in ((4., 1), (10., 2)):
                center = readings(c, g, .01, 3.075, .123, coast=coast)
                np.testing.assert_allclose(y[[0, index]], center, atol=1e-10, rtol=0)
                corner = readings(c, g, .01, 3.1, .124, coast=coast)
                self.assertTrue((abs(corner-center) <= bound(4)[[0, index], None]).all())

    def test_relaxed_residual(self):
        p = predict([[4., 6.]], [[[1., 1.]]], [0.], 2., reference_K=[1.],
                    reference_sigma_K=3., training_error_K=.5, future_error_K=2.)
        self.assertAlmostEqual(p["score"].item(), 1/8+2.5**2/11)
        self.assertAlmostEqual((p["upper_K"].item()-2)**2/8+p["score"].item(),
                               p["cutoff"])
        with self.assertRaises(ValueError):
            predict([[1, 1]], [[[1, 1]]], [0], .1, training_error_K=-1.)

    def test_loose_box_conceals_exclusion(self):
        self.assertEqual(study(1)["possible_per_branch"], [256, 256])
        self.assertEqual(study(4)["possible_per_branch"], [256, 0])
