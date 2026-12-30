import unittest
from unittest.mock import patch

import numpy as np

from benchmarks.base_probe_triangle import triangle, envelope
from benchmarks.base_probe_band import study
from benchmarks.base_probes import request
from os_physics.project import run


class TriangleCheck(unittest.TestCase):
    def test_pulse_corners_and_tail(self):
        data = request()
        windows = np.array([[0., .007], [.005, .01], [.007, .020], [.02, .05], [.045, .095]])
        probe = data["relative_probes"]["side"]
        probe["windows_s"] = windows.tolist()
        del probe["log"]
        for tau in (.0007, .003, .01):
            probe["readout"] = dict(tau_s=tau, initial_m=0.)
            point = run(data, "base_history")["relative_probes"]["side"]["candidates"][0]
            np.testing.assert_allclose(point["predicted_m"], triangle(windows, tau),
                                       atol=1e-17, rtol=0.)
        low, high = envelope(windows, .010, .004, .005)
        for tau in np.linspace(.004, .005, 17):
            values = triangle(windows, tau)
            self.assertTrue(np.all((low <= values) & (values <= high)))

    def test_lag_panel_guard(self):
        args = [.004, .006], 8, [.001, .002], [.95, 1.05], [.5e-6, 3e-6], 5
        with patch("benchmarks.base_probe_triangle.triangle", return_value=np.zeros(2)):
            with self.assertRaises(ArithmeticError):
                study(*args, 1e-14, triangle_check=True)
        coarse = study(*args, 1e-14)
        fine = study(*args, 1e-14, triangle_check=True)
        for a, b in zip(coarse["rows"], fine["rows"], strict=True):
            self.assertLess(max(b["triangle_error_m"]), 1e-17)
            self.assertTrue(np.all(np.less(b["lag_allowance_m"], a["lag_allowance_m"])))
