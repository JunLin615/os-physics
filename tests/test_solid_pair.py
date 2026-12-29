import math
import unittest

import numpy as np

from benchmarks.solid_pair import request
from os_physics.solid_gauges import solve, _compare


class Paired(unittest.TestCase):
    def test_shutter_and_lag(self):
        row = solve(**request())["pairs"]["height"]

        def average(a, b, tau):
            return (a+b)/2-tau+tau**2*(math.exp(-a/tau)-math.exp(-b/tau))/(b-a)

        top = 200*average(.5,1.,.1)
        early = 100*average(0,.5,.25)
        late = 100*average(.5,1.,.25)
        self.assertAlmostEqual(row["indicated_strain"]*1e6, top-early)
        self.assertAlmostEqual(row["simultaneous_indicated_strain"]*1e6, top-late)
        self.assertAlmostEqual(row["simultaneous_strain"]*1e6,75.)
        self.assertAlmostEqual(row["simultaneous_std"]*1e6,50/math.sqrt(12))
        self.assertAlmostEqual(row["shutter_effect"]*1e6,50.)
        self.assertAlmostEqual(row["interaction"]*1e6,late-early-50.)
        self.assertAlmostEqual(row["pose"]["mean_m"][1]*1e6,.5)
        self.assertAlmostEqual(row["pose"]["simultaneous_m"][1]*1e6,0.)

    def test_transport(self):
        gauges = solve(**request())["gauges"]
        for gauge in gauges.values():
            p = gauge["pose"]
            omega = np.array([1.,2.,3.])*1e-6
            delta = np.cross(omega, p["centroid_m"])
            scale = np.mean(gauge["window_s"])
            p.update(rotation_rad=[0*omega,omega], translation_m=[0*delta,delta],
                     mean_rad=scale*omega, mean_m=scale*delta)
        result = _compare(gauges, reference="side", sensor="top")
        np.testing.assert_allclose(result["pose"]["simultaneous_m"],0.,atol=1e-20)
        self.assertGreater(np.linalg.norm(result["pose"]["mean_m"]),1e-9)

    def test_missing_and_unfiltered(self):
        data = request()
        for spec in data["gauges"].values():
            del spec["readout"]
            spec["pose"] = False
        result = solve(**data)["pairs"]["height"]
        self.assertIsNone(result["pose"])
        self.assertLess(abs(result["interaction"]),1e-18)
        for p in data["gauges"]["top"]["patch"]["nodes_m"]:
            p[0] += .005
        self.assertEqual(solve(**data)["pairs"]["height"]["missing"], ["top"])
        data["pairs"]["height"]["sensor"] = "unregistered"
        with self.assertRaises(ValueError):
            solve(**data)
