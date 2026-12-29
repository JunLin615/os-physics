import copy
import unittest

import numpy as np

from benchmarks.bridge_projection import case
from os_physics.patch_motion import placement_study


class Placement(unittest.TestCase):
    def test_space_and_clock(self):
        data = case()
        side = data["sensors"]["low"]
        # Shrink the patch to permit an in-plane translation. Add 8 nm/m
        # of extension and a uniform 2 nm/s in-plane velocity.
        for xyz in side["patch"]["nodes_m"]:
            xyz[1] /= 2
            xyz[2] /= 2
        for t, snapshot in zip(side["times_s"], side["displacement_m"]):
            for xyz, u in zip(side["surface"]["nodes_m"], snapshot):
                u[1] += (8*xyz[1]+2*t)*1e-9
        data["projections"]["opening"]["window_s"] = [.625,.875]
        before = copy.deepcopy(data)
        scenarios = dict(nominal={}, joint=dict(sensors=dict(low=dict(
            offset_m=[0,.0625,0], clock_s=.125))),
            late=dict(sensors=dict(low=dict(clock_s=.25))),
            missed=dict(sensors=dict(low=dict(offset_m=[0,.1875,0]))))
        rows = placement_study(array=data, scenarios=scenarios)
        self.assertEqual(data, before)
        p = {name:r["projections"]["opening"] for name,r in rows.items()}
        self.assertAlmostEqual((p["joint"]["mean_m"]-p["nominal"]["mean_m"])*1e9, -.25)
        self.assertEqual(p["late"]["sensor_status"][0],"outside_record")
        self.assertEqual(p["missed"]["sensor_status"][0],"incomplete")
        np.testing.assert_allclose(rows["missed"]["sensors"]["low"]["covered_fraction"], [.25])

    def test_unknown(self):
        with self.assertRaises(ValueError):
            placement_study(array=case(), scenarios=dict(bad=dict(sensors=dict(other={}))))
