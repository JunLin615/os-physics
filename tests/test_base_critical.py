import unittest

import numpy as np

from benchmarks.base_critical import audit, direct
from benchmarks.base_gauges import request


class Critical(unittest.TestCase):
    def test_repeated_filter_and_mechanical_pole(self):
        structure = request()["structure"]
        omega = np.sqrt(4000.)
        times = np.array([0., .02, .05, .1])
        drive = np.zeros((4, 3))
        drive[:, 0] = [0., 1., -.5, 0.]
        weights = np.zeros(12)
        weights[9] = 1.
        grid = np.unique(np.r_[np.linspace(0., .1, 17), times])
        x, y = direct(structure, times, drive, grid, 2*omega, weights, 1/omega)
        # Delayed unit ramps. With the filter pole equal to the repeated
        # oscillator pole, the transient of the readout has degree two.
        u = np.maximum(grid[:, None]-times[:-1], 0.)
        jumps = np.diff(np.diff(drive[:, 0])/np.diff(times), prepend=0.)
        load = -2.5*jumps/omega**2
        free = np.exp(-omega*u)
        expected = (u-2/omega+(u+2/omega)*free) @ load
        indicated = (u-3/omega+(3/omega+2*u+omega*u*u/2)*free) @ load
        np.testing.assert_allclose(x, expected, atol=2e-14, rtol=0.)
        np.testing.assert_allclose(y, indicated, atol=2e-14, rtol=0.)

    def test_critical_crossing(self):
        middle = audit(steps=4)
        for ratio in (1-1e-10, 1+1e-10):
            case = audit(steps=4, ratio=ratio)
            self.assertLess(case["modal_max_knot_error_rad"], 1e-13)
            np.testing.assert_allclose(case["reference_rad"], middle["reference_rad"],
                                       rtol=1e-8, atol=1e-15)
        fine = audit(steps=8, mass_per_s=middle["mass_per_s"])
        self.assertAlmostEqual(fine["ratio"], 1.)
        for case in (middle, fine):
            np.testing.assert_allclose(np.add(case["integration_rad"], case["interpolation_rad"]),
                                       case["total_rad"], rtol=0., atol=1e-18)
        for name in ("integration_rad", "interpolation_rad", "total_rad"):
            self.assertLess(np.max(np.abs(fine[name])), .4*np.max(np.abs(middle[name])))

    def test_invalid(self):
        for kwargs in (dict(steps=0), dict(ratio=-1.), dict(ratio=np.nan),
                       dict(mass_per_s=-1), dict(ratio=1., mass_per_s=0.)):
            with self.assertRaises(ValueError):
                audit(**kwargs)
