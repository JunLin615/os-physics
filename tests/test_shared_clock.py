import unittest

import numpy as np

from benchmarks.base_band import experiment
from os_physics.solid_gauges import _shared_range, _samples, base_gauges


class SharedClock(unittest.TestCase):
    def test_two_turns(self):
        def gauge(rate, initial, tau):
            return dict(times_s=[0.,2.], window_s=[0.,2.], strain=[0.,2*rate],
                        samples=dict(times_s=[1.]),
                        readout=dict(tau_s=tau, initial_strain=initial))
        # With t=1+offset the derivative is (exp(-t)-.2)(exp(-t)-.8).
        a, b = gauge(0., -1., 1.), gauge(.16, -.58, .5)
        bounds = _shared_range(a,b,[-1.,1.])
        for key, root in (("max", .8), ("min", .2)):
            t = -np.log(root)
            self.assertAlmostEqual(bounds[key]["offset_s"], t-1.)
            self.assertAlmostEqual(bounds[key]["indicated_strain"], .16*t-.08-.5*root**2+root)

    def test_base(self):
        case = experiment(128,.001,.012,3)
        case["pairs"]["diagonal"]["shared_offset_s"] = [-.001,.001]
        for gauge in case["gauges"].values():
            gauge["sample_offset_s"] = [-.001,.001]
        result = base_gauges(**case)
        sampled = result["pairs"]["diagonal"]["sampled"]
        offsets = np.linspace(-.001,.001,4001)
        means = []
        for gauge in result["gauges"].values():
            at = np.asarray(gauge["samples"]["times_s"])+offsets[:,None]
            values = _samples(gauge, at.ravel())["indicated_strain"]
            means.append(np.asarray(values).reshape(-1,3).mean(axis=1))
        delta = means[1]-means[0]
        bounds = sampled["shared_offset_range"]
        for key, value in (("min", delta.min()), ("max", delta.max())):
            self.assertAlmostEqual(bounds[key]["indicated_strain"], value, delta=1e-13)
        self.assertLess(bounds["max"]["indicated_strain"], sampled["independent_offset_range"]["max"])
        self.assertLess(abs(bounds["max"]["offset_s"]), .001)

    def test_equal_clocks(self):
        case = experiment(16,0.,.005,3)
        pair = case["pairs"]["diagonal"]
        pair["shared_offset_s"] = [-.009,.01]
        def run():
            return base_gauges(**case)["pairs"]["diagonal"]["sampled"]["shared_offset_range"]
        for row in run().values():
            self.assertAlmostEqual(row["indicated_strain"], 0.)
        del case["gauges"]["xz"]["readout"]
        self.assertLess(run()["min"]["indicated_strain"], run()["max"]["indicated_strain"])
        pair["shared_offset_s"] = [-.02,.01]
        with self.assertRaisesRegex(ValueError, "shutters"):
            run()
