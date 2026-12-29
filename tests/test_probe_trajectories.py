import unittest

import numpy as np

from benchmarks.probe_trajectories import experiment
from os_physics.probe_resets import reset_prediction, trajectory_prediction


class Trajectories(unittest.TestCase):
    def test_batch_axes_and_unanchored_epoch(self):
        rng = np.random.default_rng(123)
        library = rng.normal(size=(3, 6))
        y = rng.normal(size=(5, 3, 2))
        z = rng.normal(size=(5, 3))
        mask = [False, True, False, False, True, True]
        cov = np.eye(6)+.1
        p = trajectory_prediction(y, library, cov, mask, [0, 2, 4], measured_difference_K=z)
        for i, candidate in enumerate(library):
            q = reset_prediction(y, candidate, cov, mask, [0, 2, 4], measured_difference_K=z)
            for got, expected in zip(p["branches"], q["branches"]):
                for key in ("lower_K", "upper_K", "score", "joint_score", "retained", "covered"):
                    np.testing.assert_allclose(got[key][:, i], expected[key])
            for key in ("covered", "retained"):
                np.testing.assert_array_equal(p[key+"_by_candidate"][:, i], q[key])
        self.assertEqual(p["branches"][2]["lower_K"].shape, (5, 3, 1))

    def test_cannot_mix_two_held_coordinates(self):
        p = trajectory_prediction([[[0., 0.]]], [[0., 0., 9.], [0., 9., 0.]], np.eye(3),
                                  [False, True, True], [0], measured_difference_K=[[0., 0.]])
        self.assertTrue(p["retained_by_candidate"].all())
        self.assertFalse(p["covered"].any())
        self.assertFalse(p["covered_by_candidate"].any())

    def test_noise_free_reset_alias_and_coast(self):
        pairs, library, cov, jump = experiment(runs=1, noisy=False)
        self.assertAlmostEqual(library[0, 3]-library[1, 3], jump, places=9)
        for size in (7, 8):
            mask = np.isin(np.arange(size), [1, 3, 5, 7])
            data = pairs[:, :size]
            p = trajectory_prediction(data[:, ~mask], library[:, :size],
                                      cov[:size, :size], mask, [3, 4],
                                      measured_difference_K=data[:, mask, 1]-data[:, mask, 0])
            a, b = p["branches"]
            np.testing.assert_array_equal(a["covered"], [[False, size == 7]])
            np.testing.assert_array_equal(b["covered"], [[True, False]])
            self.assertLess(b["joint_score"][0, 0], 1e-15)
            if size == 7:
                self.assertLess(a["joint_score"][0, 1], 1e-15)

    def test_empty_library_or_wrong_rank(self):
        for library in (np.zeros((0, 3)), np.zeros(3), [[1., np.nan, 0.]]):
            with self.assertRaises(ValueError):
                trajectory_prediction([[[0., 0.]]], library, np.eye(3), [True, False, True], [0])
