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
            probe["readout"] = dict(tau_s=tau, initial_m=-1e-6, lag_bounds=True)
            point = run(data, "base_history")["relative_probes"]["side"]["candidates"][0]
            return np.array(point["predicted_m"]), point["lag_bounds"]

        h = .00025
        for tau in (.001, .005, .02):
            center, bounds = at(tau)
            left, right = at(tau-h)[0], at(tau+h)[0]
            self.assertTrue(np.all(abs(right-left) <= 2*h*np.array(bounds["first_m_s"])))
            self.assertTrue(np.all(abs(right+left-2*center) <= h*h*np.array(bounds["second_m_s2"])))
        probe["readout"]["lag_bounds"] = 1
        with self.assertRaises(ValueError):
            run(data, "base_history")

    def test_initial_indication_without_drive(self):
        data = request()
        del data["acceleration_logs"]
        data["base_m_s2"] = np.zeros((len(data["times_s"]), 3)).tolist()
        probe = data["relative_probes"]["side"]
        del probe["log"]
        windows = np.array([[0., .004], [.004, .011], [.011, .033], [.02, .020001]])
        probe["windows_s"] = windows.tolist()
        a, b = windows.T
        for y0 in (-25e-9, 40e-9):
            for tau in (.004/3, .005, .05):
                probe["readout"] = dict(tau_s=tau, initial_m=y0, lag_bounds=True)
                point = run(data, "base_history")["relative_probes"]["side"]["candidates"][0]
                bound = point["lag_bounds"]
                left, right = np.exp(-a/tau), np.exp(-b/tau)
                expected = y0*tau*(left-right)/(b-a)
                first = y0*((1+a/tau)*left-(1+b/tau)*right)/(b-a)
                second = y0*(a*a*left-b*b*right)/(tau**3*(b-a))
                np.testing.assert_allclose(point["predicted_m"], expected, rtol=1e-10)
                self.assertTrue(np.all(abs(first) <= np.array(bound["first_m_s"])*(1+1e-12)))
                self.assertTrue(np.all(abs(second) <= np.array(bound["second_m_s2"])*(1+1e-12)))
                if tau == .004/3:
                    self.assertAlmostEqual(abs(second[0])/bound["second_m_s2"][0], 1.)
                self.assertLess(bound["first_m_s"][-1], abs(y0)/.02)
