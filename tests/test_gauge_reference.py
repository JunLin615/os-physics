import unittest

import numpy as np

from benchmarks.gauge_reference import case
from benchmarks.poisson_gauges import case as optical
from os_physics.identify import solve


class ThermalReference(unittest.TestCase):
    def test_covariance(self):
        # Linearization in microstrain and K. First 4 gauge readings, then
        # one reference measurement and one bath measurement per run.
        H = np.zeros((9, 8))
        H[:4,:3] = [[0,1,0],[5,1,5],[10,1,10],[0,1,10]]
        sensitivity = np.array([18,18,18,-2])
        H[:4,3] = -sensitivity
        H[:4,4:] = np.diag(sensitivity)
        H[4:,3:] = np.eye(5)
        for mode in ("common", "separate"):
            R = np.diag([1.]*4+[.02**2]*5)
            R[4:,4:] += .2**2
            if mode == "separate":
                R[4,5:] = R[5:,4] = 0.
            C = np.linalg.inv(H.T @ np.linalg.solve(R,H))
            result = solve(**case(mode))
            scales = np.array([1e6]*3+[1.]*5)
            np.testing.assert_allclose(result["covariance"]*np.outer(scales, scales),
                                       C, atol=1e-7, rtol=1e-7)
            for row, weights in zip(result["holdout"], [[-10,1,-10,-18],[0,1,-10,2]]):
                self.assertAlmostEqual(row["parameter_std"]*1e6,
                                       np.sqrt(weights @ C[:4,:4] @ weights), places=6)

    def test_window_datum(self):
        run = optical()["experiments"][0]
        path = "case/thermal/reference_K"
        run["bindings"] = {path: "datum"}
        run["observations"] = [dict(path="input/"+path, value=300., sigma=.1),
                               run["observations"][1]]
        result = solve(source="synthetic free thickness", initial=dict(datum=301.), experiments=[run])
        self.assertAlmostEqual(result["estimates"][0], 300.)
        self.assertAlmostEqual(result["std"][0], 1/np.hypot(10, .004*2e-5/4e-9))
