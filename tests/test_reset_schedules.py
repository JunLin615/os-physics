import unittest
import numpy as np
from os_physics.probe_resets import solve


class Schedules(unittest.TestCase):
    def setUp(self):
        self.data = dict(training_K=[[[0,1],[0,2],[0,3]]], library_K=[[0]*6],
                         covariance_K2=np.eye(6)+.25, holdout=[False,True]*3,
                         measured_difference_K=[[2,4,6]])

    def test_correlated(self):
        cov = self.data["covariance_K2"] + np.diag(np.arange(6))
        cov += .1*np.outer(np.arange(6), np.arange(6))
        self.data["covariance_K2"] = cov
        branch, = solve(**self.data, reset_schedules=[[2,4]])["branches"]
        x = np.repeat(np.eye(3), 2, axis=0)
        w = np.linalg.inv(cov)
        y = np.array([1,2,2,4,3,6])
        r = y-x @ np.linalg.solve(x.T @ w @ x, x.T @ w @ y)
        self.assertAlmostEqual(branch["joint_score"][0][0], r @ w @ r)
        self.assertEqual(branch["dof"], 3)
        self.assertEqual(branch["bounded_indices"], [1,3,5])

    def test_legacy(self):
        a = solve(**self.data, reset_indices=[0,3])
        b = solve(**self.data, reset_schedules=[[],[3]])
        for x,y in zip(a["branches"], b["branches"]):
            x.pop("reset_index")
            y.pop("reset_schedule")
        self.assertEqual(a,b)

    def test_saturated(self):
        branch, = solve(**self.data, reset_schedules=[[1,2,3,4,5]])["branches"]
        self.assertEqual(branch["dof"], 0)
        self.assertEqual(branch["bounded_indices"], [])
        self.assertTrue(branch["covered"][0][0])

    def test_invalid(self):
        for bad in ([], [[0]], [[1,1]], [[2,1]], [[1],[1]], [[True]], [[6]]):
            with self.assertRaises(ValueError):
                solve(**self.data, reset_schedules=bad)
