import json
from copy import deepcopy
from pathlib import Path
import unittest

import numpy as np

from os_physics.patch_motion import array_history


class Array(unittest.TestCase):
    def setUp(self):
        self.case = json.loads(Path("studies/patch_array.json").read_text())
        self.side = self.case["sensors"]["side"]

    def test_rigid(self):
        row = array_history(**self.case)["sensors"]["side"]
        np.testing.assert_allclose(row["relative"]["mean_m"], [1e-9, 0, -1.5e-9], atol=1e-23)
        np.testing.assert_allclose(row["relative"]["mean_rad"], [0, 1.5e-9, 0], atol=1e-23)
        for v in row["simultaneous"].values():
            np.testing.assert_allclose(v, 0, atol=1e-23)
        self.assertAlmostEqual(row["sampling"][1]["worst_mean_error"], 1.)

    def test_partial(self):
        bad = self.case["sensors"]["edge"] = deepcopy(self.side)
        bad["patch"]["nodes_m"][1][1] = 2
        rows = array_history(**self.case)["sensors"]
        self.assertIsNone(rows["edge"]["relative"])
        self.assertAlmostEqual(rows["edge"]["covered_fraction"][0], .5)
        self.assertIsNotNone(rows["side"]["relative"])

    def test_time_range(self):
        self.side.update(times_s=[1, 2], window_s=[1, 2])
        row = array_history(**self.case)["sensors"]["side"]
        self.assertIsNone(row["simultaneous"])
        self.assertIsNotNone(row["relative"])
        self.side["window_s"] = [0, 2]
        with self.assertRaises(ValueError):
            array_history(**self.case)

    def test_projection(self):
        extra = self.case["sensors"]["extra"] = deepcopy(self.side)
        extra.update(times_s=[.5,.75,1], displacement_m=[
            [[.5e-9,0,-1.5e-9],[.5e-9,0,-1.5e-9],[2e-9,0,-1.5e-9]],
            [[.75e-9,2e-9,-2.25e-9],[.75e-9,2e-9,-2.25e-9],[3e-9,2e-9,-2.25e-9]],
            self.side["displacement_m"][1]])
        # Linear 0 to 2 nm and a 0, -2, 0 nm tent have zero covariance.
        for v in self.side["displacement_m"][1]:
            v[2] += 2e-9
        spec = dict(window_s=[.5,1], weights=dict(side=[0,0,1], extra=[0,-1,0]))
        r = array_history(**self.case, projections=dict(diff=spec))["projections"]["diff"]
        np.testing.assert_allclose(np.array(r["covariance_m2"])*1e18, np.eye(2)/3, atol=1e-13)
        self.assertAlmostEqual(r["mean_m"]*1e9, 0.)
        self.assertAlmostEqual(r["temporal_std_m"]*1e9, np.sqrt(2/3))
        spec["window_s"] = [0,1]
        r = array_history(**self.case, projections=dict(diff=spec))["projections"]["diff"]
        self.assertEqual(r["sensor_status"], ["outside_record"]*2)

    def test_common_and_independent_offsets(self):
        self.case["sensors"]["copy"] = deepcopy(self.side)
        reg = dict(datum_m=.01, sensor_m=.002)
        spec = dict(window_s=[.5,1], weights=dict(side=[0,0,1], copy=[0,0,-1]),
                    registration=reg)
        def result():
            return array_history(**self.case, projections=dict(p=spec))["projections"]["p"]["registration"]
        r = result()
        self.assertEqual(r["datum_bound_m"], 0.)
        self.assertAlmostEqual(r["sensor_bound_m"]*1e12, 9.)
        reg.update(cone_rad=-.1)
        with self.assertRaises(ValueError):
            result()

    def test_cone(self):
        for row in self.side["displacement_m"]:
            for v in row:
                v[0] += 2e-9
        spec = dict(window_s=[.5,1], weights=dict(side=[0,0,1]),
                    registration=dict(cone_rad=np.pi/6))
        def bounds():
            return np.array(array_history(**self.case, projections=dict(p=spec))[
                "projections"]["p"]["registration"]["mean_range_m"])*1e9
        np.testing.assert_allclose(bounds(), [-1,1], atol=1e-12)
        spec["weights"]["side"] = [1,0,0]
        np.testing.assert_allclose(bounds(), [np.sqrt(3),2], atol=1e-12)
