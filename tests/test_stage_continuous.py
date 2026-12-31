import unittest
import numpy as np

from os_physics.stage_continuous import solve
from test_stage_transfer import reference


def reduced():
    return dict(mass_kg=[[2,.25],[.25,.1]], stiffness_N_m=[[2e7,0],[0,5e6]],
                damping_Ns_m=[[0,0],[0,0]], times_s=[0,.00015,.00045],
                force_N=[[1,1],[1,1]], normals=[[0,1]], gaps_m=[5e-8],
                stops_N_m=[1e7], scan_s=1e-5, direction=dict(force_N=[[1,1],[1,1]]))


class Continuous(unittest.TestCase):
    def test_reference(self):
        data = solve(**reduced())
        first, last = data["events"]
        self.assertTrue(first["closing"])
        self.assertFalse(last["closing"])
        np.testing.assert_allclose([first["time_s"], last["time_s"]],
                                   [91.0022792e-6,377.291572e-6], atol=1e-12, rtol=0)
        np.testing.assert_allclose([first["shift_s"], *data["samples"][0]["delta_m"][::-1]],
                                   reference(), rtol=1e-4, atol=0)
        self.assertAlmostEqual(first["moving_delta_m"][1], 0., 17)

    def test_moving_gap(self):
        data = reduced()
        data["direction"] = dict(gaps_m=[1e-8],mass_kg=[[.1,0],[0,0]],stops_N_m=[1e6])
        exact = solve(**data)
        def trace(scale):
            shifted = dict(data)
            for key, value in data["direction"].items():
                shifted[key] = (np.array(data[key])+scale*np.array(value)).tolist()
            row = solve(**shifted)
            return np.r_[row["events"][1]["time_s"], row["samples"][-1]["q_m"]]
        np.testing.assert_allclose([exact["events"][1]["shift_s"], *exact["samples"][-1]["delta_m"]],
                                   (trace(.0001)-trace(-.0001))/.0002, rtol=1e-6, atol=0)

    def test_initial_event(self):
        with self.assertRaisesRegex(ValueError, "away"):
            solve(**dict(reduced(), gaps_m=[0.]))
