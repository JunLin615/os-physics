import unittest

import numpy as np

from os_physics.probe_coverage import bias_prediction, epoch_prediction


class Epochs(unittest.TestCase):
    def test_projection_spends_other_training_cost(self):
        y = [[[0., 1.], [1., 5.], [2., 5.]]]
        p = epoch_prediction(y, [[0., 0.]]*3, [9, 2, 9], [[-2., -1.]], [2], 1.,
                             measured_difference_K=[[4.]])
        np.testing.assert_array_equal(p["epochs"], [2, 9])
        np.testing.assert_allclose(p["bias_K"], [[4., 2.]])
        self.assertEqual(p["dof"], 2)
        # Epoch 9 consumes (-1)^2/2 + 1^2/2. One reading at epoch 2
        # gives prediction variance 4 and nearest mean 3.
        width = 2*np.sqrt(p["cutoff"]-1)
        self.assertAlmostEqual(p["lower_K"].item(), 2-width)
        self.assertAlmostEqual(p["upper_K"].item(), 3+width)
        self.assertAlmostEqual(p["joint_score"].item(), 1.25)

    def test_joint_set_excludes_projected_corner(self):
        z = np.array([[-3., 3.], [3., 3.]])
        p = epoch_prediction([[[0., 0.]]]*2, [[0., 0.]], [0], [[0., 0.]]*2, [0, 0], 1.,
                             measured_difference_K=z)
        self.assertTrue(((p["lower_K"] < z) & (z < p["upper_K"])).all())
        np.testing.assert_allclose(p["joint_score"], [9., 3.])
        np.testing.assert_array_equal(p["covered"], [False, True])

    def test_single_epoch_agrees(self):
        y = [[[0., .03], [0., .15]], [[0., 1.], [0., -2.]]]
        box = [[0., .1], [.12, .22]]
        p = epoch_prediction(y, box, [1, 1], [[0., .3]], [1], .02)
        q = bias_prediction(y, box, [0., .3], .02)
        for key in ("lower_K", "upper_K"):
            np.testing.assert_allclose(p[key][:, 0], q[key])
        np.testing.assert_array_equal(p["retained"], [True, False])
        self.assertNotIn("covered", p)

    def test_invalid_inputs(self):
        data = dict(training_K=[[[1., 2.]]], epoch=[1], difference_bounds_K=[[0., 1.]],
                    future_bounds_K=[[0., 1.]], future_epoch=[1], sigma_K=.02)
        for bad in (dict(future_epoch=[2]), dict(epoch=[1.5]), dict(future_bounds_K=[[1., 0.]]),
                    dict(measured_difference_K=[1.]), dict(sigma_K=0.), dict(coverage=1.),
                    dict(training_K=[[[np.nan, 1.]]])):
            with self.assertRaises(ValueError):
                epoch_prediction(**(data | bad))
