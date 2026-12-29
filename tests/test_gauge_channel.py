import unittest

import numpy as np

from benchmarks.gauge_channel import request
from os_physics.patch_motion import strain


class Channel(unittest.TestCase):
    def test_compensation(self):
        row = strain(**request())["channel"]
        np.testing.assert_allclose(np.array(row["means_m"])*1e6, [.2625,0,-.2625])
        self.assertLess(row["temporal_std_m"], 1e-18)
        self.assertLess(abs(row["mean_m"]), 1e-18)
        self.assertLess(row["covariance_m2"][0][2], -1e-15)

    def test_partial_rigid(self):
        data = request()
        data["channel"].update(arm_m=[.002,0,0], axis=[0,3,0])
        data["window_s"] = [.15,.6]
        # Local time ranges from .1 to .4. Rotation about gauge center.
        nodes = np.array(data["surface"]["nodes_m"])
        for points, key in [(nodes, "displacement_m"),
                            (nodes[data["mid_edges"]].mean(axis=1), "mid_displacement_m")]:
            data[key][1] = np.cross([0,0,.001], points-[.01,.005,.007])+[0,1e-6,0]
        row = strain(**data)["channel"]
        np.testing.assert_allclose(np.array(row["means_m"])*1e6, [.25,.5,0], atol=1e-12)
        np.testing.assert_allclose(np.array(row["covariance_m2"])*1e12,
                                   np.outer([1,2,0],[1,2,0])*.3**2/12, atol=1e-12)
        self.assertAlmostEqual(row["temporal_std_m"]*1e6, .9/np.sqrt(12))

    def test_invalid(self):
        data = request()
        for arg in [dict(pose=False), dict(channel=dict(data["channel"], axis=[0,0,0]))]:
            with self.assertRaises(ValueError):
                strain(**dict(data, **arg))
