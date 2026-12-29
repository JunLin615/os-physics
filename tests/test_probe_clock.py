import unittest

import numpy as np

from benchmarks.probe_clock import request
from os_physics.probe_resets import events


class Clock(unittest.TestCase):
    def test_joint(self):
        data = request()
        rows = events(**data)["scenarios"]
        self.assertEqual([r["prediction"]["covered"][0] for r in rows], [True,False,True,True])
        W = np.linalg.inv(data["covariance_K2"])
        for row, epochs in zip(rows[1::2], ([0,0,0,1,1], [0,0,1,2,2])):
            self.assertEqual(row["query_s"], [0.,.96,1.8,3.1,4.])
            A = np.eye(max(epochs)+1)[epochs]
            residual = np.array([.1,.1,.5-.32,.3-.01,.4-.1])
            error = residual-A @ np.linalg.solve(A.T @ W @ A, A.T @ W @ residual)
            score = row["prediction"]["branches"][0]["joint_score"][0][0]
            self.assertAlmostEqual(score, error @ W @ error)

    def test_domain(self):
        data = request()
        row = data["scenarios"][0]
        for delay in ([0.], [0.,1.,0.,0.,0.], [0.,0.,0.,2.,0.], [0.,0.,np.nan,0.,0.]):
            row["delay_s"] = delay
            with self.assertRaises(ValueError):
                events(**data)
        row["delay_s"] = [2.,0.,0.,0.,0.]
        self.assertEqual(events(**data)["scenarios"][0]["status"], "outside_model")

    def test_constant(self):
        data = request()
        data["scenarios"] = [dict(delay_s=d, resets_s=[2.9]) for d in (.2, [.2]*5)]
        first, second = events(**data)["scenarios"]
        self.assertEqual(first["prediction"], second["prediction"])
