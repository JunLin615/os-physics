import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve
from os_physics.stop_motion import _panel


class StopMotion(unittest.TestCase):
    def setUp(self):
        path = Path(__file__).parents[1]/"examples/stop_motion.json"
        self.case = json.loads(path.read_text())

    def test_hidden_time_interval(self):
        data = solve(self.case)
        for key, target in (("mean_active_m2", 25.e-6), ("mean_advancing_m2", 12.5e-6),
                            ("impulse_N_s", 25./24), ("mean_energy_J", 2.5e-5/960),
                            ("integrated_power_J", 0.), ("integrated_rate_N", 0.)):
            lo, hi = data[key]
            self.assertLessEqual(lo, target)
            self.assertGreaterEqual(hi, target)
        self.assertGreater(data["mean_active_m2"][0], 23.e-6)
        self.assertEqual(data["force_change_N"], [0., 0.])
        self.assertEqual(data["stored_change_J"], [0., 0.])
        self.assertEqual(solve(dict(self.case, velocity_m_s=[[0.]*6]*2))["impulse_N_s"], [0., 0.])

    def test_nonuniform_time_and_moving_patch(self):
        x = np.array([0., 1., 0., .5, .5, 0.])
        t = np.array([0., .2, 1.])
        # p=x+t-1. Active fraction t², compression t³/3, energy t⁴/12.
        model = dict(self.case, times_s=t.tolist(), penetration_m=[(x+s-1).tolist() for s in t],
                     velocity_m_s=[[1.]*6]*3, area_m2=.5, stiffness_N_m3=2., panels=12)
        data = solve(model)
        for key, target in (("mean_active_m2", 1/6), ("mean_advancing_m2", 1/6),
                            ("impulse_N_s", 1/12), ("mean_energy_J", 1/60),
                            ("integrated_power_J", 1/12), ("integrated_rate_N", 1/3)):
            lo, hi = data[key]
            self.assertLess(lo, target)
            self.assertGreater(hi, target)
        np.testing.assert_allclose(data["force_change_N"], 1/3)
        np.testing.assert_allclose(data["stored_change_J"], 1/12)

    def test_perturbed_knot_data(self):
        errors = dict(node_error_m=[[1.e-9]*6]*2, velocity_error_m_s=[[2.e-8]*6]*2, gap_error_m=1.e-9)
        out = solve(dict(self.case, **errors))
        # Uniform signed errors. Shift both endpoints and change slopes
        # by opposite signs. The whole field is a scalar parabola.
        for sign in (-1., 1.):
            speed = 1.e-6+sign*2.e-8
            half = (.25+(-1.875e-7+sign*2.e-9)/speed)**.5
            for key, value in (("mean_active_m2", 1.e-4*half),
                               ("impulse_N_s", 5.e7*speed*4*half**3/3)):
                lo, hi = out[key]
                self.assertLess(lo, value)
                self.assertGreater(hi, value)

    def test_panel_cubic(self):
        from numpy.polynomial import Polynomial
        f = Polynomial([.7, -1., .2, 3.])
        d = f.deriv()
        values = [f(0.), d(0.), f(2.), d(2.)]
        p, v = _panel(.2, .8, 2.)
        for t in (.1, .5, .9):
            a = 1.-t
            self.assertAlmostEqual([a**3, 3*t*a**2, 3*t*t*a, t**3] @ p @ values, f(.4+1.2*t))
            self.assertAlmostEqual([a*a, 2*t*a, t*t] @ v @ values, d(.4+1.2*t))

    def test_inputs(self):
        for change in (dict(times_s=[0., 0.]), dict(panels=True), dict(penetration_m=[[1.]*6]),
                       dict(depth=-1), dict(gap_error_m=-1.), dict(node_error_m=[[-1.]*6]*2),
                       dict(velocity_error_m_s=[[float("inf")]*6]*2)):
            with self.assertRaises(ValueError):
                solve(dict(self.case, **change))
