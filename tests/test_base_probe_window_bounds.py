import unittest

import numpy as np

from benchmarks.base_probes import request
from os_physics.project import run


class WindowBounds(unittest.TestCase):
    def setUp(self):
        self.data = request()
        self.probe = self.data["relative_probes"]["side"]
        del self.probe["log"]
        self.probe["window_bounds"] = True

    def read(self, windows):
        self.probe["windows_s"] = windows.tolist()
        point = run(self.data, "base_history")["relative_probes"]["side"]["candidates"][0]
        return np.array(point["predicted_m"]), point["window_bounds"]

    def test_lag_memory_exact_derivatives(self):
        del self.data["acceleration_logs"]
        self.data["base_m_s2"] = np.zeros((len(self.data["times_s"]), 3)).tolist()
        tau, y0 = .005, -40e-9
        self.probe["readout"] = dict(tau_s=tau, initial_m=y0)
        w = np.array([[0., .004], [.011, .033], [.033, .1]])
        mean, bounds = self.read(w)
        expected = (y0*np.exp(-w/tau)-mean[:, None])*[-1, 1]/np.diff(w)
        np.testing.assert_allclose(bounds["endpoint_derivatives_m_s"], expected)
        self.assertAlmostEqual(bounds["speed_m_s"], abs(y0)/tau)
        self.assertAlmostEqual(bounds["acceleration_m_s2"], abs(y0)/tau**2)

    def test_adjacent_times(self):
        del self.data["acceleration_logs"]
        a = .02
        windows = np.array([[a, np.nextafter(a, 1.)]])
        self.data["base_m_s2"] = [[0., 0., 0.], [0., 0., .1]]
        _, bounds = self.read(windows)
        # As width vanishes each endpoint derivative tends to half the speed.
        half_speed = (np.cos(np.sqrt(12000.)*a)-1)/24000.
        np.testing.assert_allclose(bounds["endpoint_derivatives_m_s"], half_speed, rtol=1e-12)
        self.data["base_m_s2"][1][2] = 0.
        self.probe["readout"] = dict(tau_s=.005, initial_m=40e-9)
        _, bounds = self.read(windows)
        half_speed = -40e-9*np.exp(-a/.005)/.01
        np.testing.assert_allclose(bounds["endpoint_derivatives_m_s"], half_speed, rtol=1e-12)

    def test_taylor_across_drive_knots(self):
        self.data.update(mass_per_s=7., stiffness_s=.0001)
        self.probe.update(axis=[.6, 0., .8])
        w = np.array([[.007, .02], [.003, .011], [.02, .05]])
        shifts = np.array([[.0001, -.0002], [-.0002, .0001], [-.0001, -.0001]])
        for lag in (False, True):
            if lag:
                self.probe["readout"] = dict(tau_s=.005, initial_m=40e-9)
            mean, bounds = self.read(w)
            change = self.read(w+shifts)[0]-mean
            linear = np.sum(bounds["endpoint_derivatives_m_s"]*shifts, axis=1)
            a, b = shifts.T
            remainder = bounds["acceleration_m_s2"]*(a*a+a*b+b*b)/6
            self.assertTrue(np.all(abs(change-linear) <= remainder))
            self.assertTrue(np.all(abs(change) <= bounds["speed_m_s"]*abs(shifts).mean(axis=1)))
            step = 1e-7
            for j, offset in enumerate(step*np.eye(2)):
                fd = (self.read(w+offset)[0]-self.read(w-offset)[0])/(2*step)
                np.testing.assert_allclose(fd, np.array(bounds["endpoint_derivatives_m_s"])[:, j],
                                           rtol=1e-6, atol=1e-12)
        self.probe["window_bounds"] = 1
        with self.assertRaises(ValueError):
            self.read(w)
