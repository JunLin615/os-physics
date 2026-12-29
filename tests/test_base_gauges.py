import unittest

import numpy as np

from benchmarks.base_gauges import request
from os_physics.project import record, replay, run


class BaseGauges(unittest.TestCase):
    def test_constant_acceleration(self):
        w = np.sqrt(12000.)
        data = request(256)
        fields = run(data, "base_gauges")
        t = np.asarray(data["times_s"])
        np.testing.assert_allclose(fields["gauges"]["xz"]["strain"],
                                   -2.5*(1-np.cos(w*t))/w**2, atol=1e-14)

        def mean(name):
            sample = np.asarray(data["gauges"][name]["sample_times_s"])
            tau = .005
            r = tau*w
            response = (np.cos(w*sample)+r*np.sin(w*sample)+r*r*np.exp(-sample/tau))/(1+r*r)
            return -2.5*(1-response.mean())/w**2

        pair = fields["pairs"]["axial"]["sampled"]
        self.assertLess(abs(pair["indicated_strain"]-(mean("yz")-mean("xz"))), 1e-9)
        np.testing.assert_allclose(pair["simultaneous_difference"], 0., atol=1e-14)

    def test_modes(self):
        data = request()
        data["count"] = 2
        result = run(data, "base_gauges")
        self.assertAlmostEqual(result["pairs"]["axial"]["sampled"]["indicated_strain"], 0.)
        data["count"] = 1
        with self.assertRaises(ValueError):
            run(data, "base_gauges")

    def test_replay(self):
        path = "pairs/axial/sampled/indicated_strain"
        case = record(request(), analysis="base_gauges", source="synthetic", revision="test",
                      readings={path: dict(unit="1", absolute=1e-12)})
        self.assertTrue(replay(case)["within"])
        case["case"]["gauges"]["yz"]["sample_times_s"] = [.01,.03,.05]
        self.assertFalse(replay(case)["within"])
