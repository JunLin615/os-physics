import unittest

import numpy as np

from os_physics.probe_coverage import epoch_prediction
from os_physics.probe_resets import reset_prediction


class Resets(unittest.TestCase):
    def test_gls_with_cross_epoch_noise(self):
        rng = np.random.default_rng(32)
        a = rng.normal(size=(6, 6))
        cov = a @ a.T+np.eye(6)
        mean = rng.normal(size=6)
        mask = np.array([True, False, False, False, True, False])
        residual = rng.normal(size=(4, 6))
        data = mean+residual
        train = np.stack([np.zeros_like(data), data], axis=-1)[:, ~mask]
        p = reset_prediction(train, mean, cov, mask, [3], measured_difference_K=data[:, mask])
        b = p["branches"][0]
        # Independent calculation by explicitly fitting both offsets using GLS.
        design = np.repeat(np.eye(2), 3, axis=0)
        precision = np.linalg.inv(cov)
        weight = design.T @ precision
        bias = np.linalg.solve(weight @ design, weight @ residual.T)
        diff = residual.T-design @ bias
        np.testing.assert_allclose(b["joint_score"], np.sum(diff*(precision @ diff), axis=0))
        # Project each endpoint by minimizing over the other held value and both offsets.
        for i, j in enumerate(np.flatnonzero(mask)):
            keep = ~mask.copy()
            keep[j] = True
            x = design[keep]
            w = np.linalg.inv(cov[np.ix_(keep, keep)])
            for endpoint in (b["lower_K"], b["upper_K"]):
                y = residual.copy()
                y[:, j] = endpoint[:, i]-mean[j]
                d = y[:, keep].T
                r = d-x @ np.linalg.solve(x.T @ w @ x, x.T @ w @ d)
                np.testing.assert_allclose(np.sum(r*(w @ r), axis=0), b["cutoff"])
        q = reset_prediction(train, mean, cov, mask, [3])["branches"][0]
        for key in ("score", "lower_K", "upper_K"):
            np.testing.assert_array_equal(q[key], b[key])

    def test_no_training_anchor_preserves_relative_check(self):
        # One training pair in epoch 1, none in epoch 2.
        p = reset_prediction([[[0., 1.]]]*2, np.zeros(3), np.eye(3),
                             [False, True, True], [2, 1],
                             measured_difference_K=[[60., 60.], [1., 10.]])
        a, b = p["branches"]
        np.testing.assert_array_equal(a["anchored"], [True, False])
        np.testing.assert_array_equal(b["anchored"], [False, False])
        self.assertEqual(b["lower_K"].shape, (2, 0))
        np.testing.assert_allclose(b["joint_score"], [0., 40.5])
        np.testing.assert_array_equal(a["covered"], [False, True])
        np.testing.assert_array_equal(b["covered"], [True, False])
        self.assertTrue(p["covered"].all())

    def test_independent_limit_matches_prior_projection(self):
        pairs = [[[0., 1.], [0., 1.2], [0., 3.]]]
        held = [[2., 5.]]
        mean = np.arange(5.)
        mask = [False, False, True, False, True]
        p = reset_prediction(pairs, mean, 2*np.eye(5), mask, [0, 3], measured_difference_K=held)
        for b, label in zip(p["branches"], [0, 1]):
            box = np.column_stack([mean, mean])
            q = epoch_prediction(pairs, box[~np.array(mask)], [0, 0, label], box[mask],
                                 [0, label], 1., measured_difference_K=held)
            for key in ("dof", "score", "joint_score", "lower_K", "upper_K"):
                np.testing.assert_allclose(b[key], q[key])

    def test_last_sample_alone_cannot_test_its_zero(self):
        p = reset_prediction([[[0., 0.], [0., 1.]]], np.zeros(3), np.eye(3),
                             [False, False, True], [2], measured_difference_K=[[100.]])
        b = p["branches"][0]
        self.assertFalse(b["anchored"].any())
        np.testing.assert_allclose(b["joint_score"], [.5])
        np.testing.assert_array_equal(b["score"], b["joint_score"])

    def test_invalid(self):
        data = dict(training_K=[[[0., 0.]]], physical_difference_K=np.zeros(3),
                    covariance_K2=np.eye(3), holdout=[True, True, False], reset_indices=[0])
        for bad in (dict(reset_indices=[1, 1]), dict(reset_indices=[3]),
                    dict(reset_indices=[.5]), dict(holdout=[1, 1, 0]),
                    dict(covariance_K2=np.ones((3, 3))), dict(covariance_K2=np.triu(np.ones((3, 3)))),
                    dict(training_K=[[[0., np.nan]]]), dict(measured_difference_K=[1., 2.])):
            with self.assertRaises(ValueError):
                reset_prediction(**(data | bad))
