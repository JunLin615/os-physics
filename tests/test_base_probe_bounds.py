import unittest

import numpy as np

from benchmarks.base_probes import request
from os_physics.project import run


class LagBounds(unittest.TestCase):
    def test_axial_impulse(self):
        data = request()
        data["relative_probes"]["side"]["readout"] = dict(
            tau_s=.005, initial_m=0., lag_bounds=True)
        result = run(data, "base_history")["relative_probes"]["side"]
        bounds = result["candidates"][0]["lag_bounds"]
        # Before 9 ms the impulse is the 7 ms rising triangle plus
        # 2 ms of the falling edge. By 30 ms it has reached .010 m/s.
        first = .0035+.002*(1-1/13)
        np.testing.assert_allclose(bounds["first_m_s"],
                                   [first, .02/(.021*np.sqrt(12000))], rtol=1e-12)
        np.testing.assert_allclose(bounds["second_m_s2"],
                                   [4*first/.007, .04/.021], rtol=1e-12)

    def test_damped_mixed_axes(self):
        data = request()
        data.update(mass_per_s=7., stiffness_s=.0001)
        probe = data["relative_probes"]["side"]
        probe.update(axis=[.6, 0., .8], windows_s=[[0., .1], [.005, .022], [.029, .035]])
        del probe["log"]
        def at(tau):
            probe["readout"] = dict(tau_s=tau, initial_m=0., lag_bounds=True)
            point = run(data, "base_history")["relative_probes"]["side"]["candidates"][0]
            return np.array(point["predicted_m"]), point["lag_bounds"]

        h = .00025
        for tau in (.001, .005, .02):
            center, bounds = at(tau)
            left, right = at(tau-h)[0], at(tau+h)[0]
            self.assertTrue(np.all(abs(right-left) <= 2*h*np.array(bounds["first_m_s"])))
            self.assertTrue(np.all(abs(right+left-2*center) <= h*h*np.array(bounds["second_m_s2"])))
        probe["readout"]["initial_m"] = 1e-6
        with self.assertRaises(ValueError):
            run(data, "base_history")
