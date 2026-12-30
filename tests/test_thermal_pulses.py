import json
from pathlib import Path
import unittest

import numpy as np
from scipy.linalg import expm

import os_physics
from os_physics.thermal_pulses import advance


class Pulses(unittest.TestCase):
    def test_detached(self):
        case = json.loads((Path(__file__).parents[1]/"examples/thermal_pulses.json").read_text())
        a, b = os_physics.solve(case)["history"]
        x = (np.exp(-.75)-np.exp(-.25))/2
        np.testing.assert_allclose(a["end_rise_K"], [1+x, 1-x], atol=1e-14, rtol=0)
        np.testing.assert_allclose(b["integral_K_s"], a["end_rise_K"], atol=1e-14, rtol=0)

    def test_consistent_mass(self):
        C = np.array([[2., .5], [.5, 3.]])
        K = np.array([[3., -2.], [-2., 2.]])
        start = np.array([.3, -.6])
        times = [1., .3, 0., .3]
        Q = np.array([[0, 2], [-1, 0], [1, 1], [0, .5]])
        y, integral, defect = advance(C, K, start, 1., times, Q)
        B = np.zeros((4, 4))
        B[:2, :2] = -np.linalg.solve(C, K)
        B[2:, :2] = np.eye(2)
        state = np.r_[start, 0., 0.]
        last = 0.
        for i in np.argsort(times):
            state = expm((times[i]-last)*B) @ state
            state[:2] += np.linalg.solve(C, Q[i])
            last = times[i]
        np.testing.assert_allclose(np.r_[y, integral], state, atol=2e-14, rtol=0)
        np.testing.assert_allclose(defect, 0., atol=2e-14)

    def test_validation(self):
        for c, k, t in ((0, 1, .1), (1, -1, .1), (1, 1, -.1), (1, 1, np.inf)):
            with self.assertRaises(ValueError):
                advance([[c]], [[k]], [0], 1, [t], [[2]])
        with self.assertRaises(ValueError):
            advance(np.eye(2), [[1, 1], [0, 1]], [0, 0], 1, [], [])

    def test_mean_time_and_exposure(self):
        def case(g):
            return dict(kind="thermal_pulses", initial_rise_K=[0.], capacity_J_K=[[1.]],
                        segments=[dict(duration_s=1., conductance_W_K=[[g]], offsets_s=[.25],
                                       support_s=[[0., 1.]], impulses_J=[[1.]])])
        for rate in [0., 1e-9, .4, 3., 2000.]:
            r = os_physics.solve(case(rate))["history"][0]
            mean = np.exp(-.75*rate)
            high = .75*np.exp(-rate)+.25
            np.testing.assert_allclose(r["end_range_K"][0], [mean, high], atol=1e-15)
            def area(t):
                return -np.expm1(-rate*t)/rate if rate else t
            np.testing.assert_allclose(r["integral_range_K_s"][0], [.75*area(1.), area(.75)],
                                       atol=3e-15, rtol=0.)
        data = case(1.)
        data["segments"][0]["support_s"] = [[.3, .5]]
        with self.assertRaises(ValueError):
            os_physics.solve(data)

    def test_switched_spread(self):
        case = json.loads((Path(__file__).parents[1]/"examples/thermal_pulses.json").read_text())
        first, last = case["segments"]
        first.update(support_s=[[0., 1.], [.5, .875]])
        last.update(conductance_W_K=[[2., -1.], [-1., 1.]])
        ranges = os_physics.solve(case)["history"]
        first.pop("support_s")
        first.update(offsets_s=[0., 1., .5, .875],
                     impulses_J=[[1.5, 0.], [.5, 0.], [0., 2/3], [0., 4/3]])
        for outer, r in zip(ranges, os_physics.solve(case)["history"]):
            for key, field in (("end_range_K", "end_rise_K"), ("integral_range_K_s", "integral_K_s")):
                lo, hi = np.asarray(outer[key]).T
                value = np.array(r[field])
                self.assertTrue(np.all((lo-1e-14 <= value) & (value <= hi+1e-14)))

    def test_bounded_power(self):
        from scipy.integrate import quad
        s = dict(duration_s=1., offsets_s=[.375], impulses_J=[[1.]],
                 support_s=[[0., 1.]], max_rate_per_s=[2.])
        case = dict(kind="thermal_pulses", initial_rise_K=[0.], capacity_J_K=[[1.]], segments=[s])
        for rate in [0., 1e-10, .3, 1., 2000.]:
            s["conductance_W_K"] = [[rate]]
            row = os_physics.solve(case)["history"][0]
            def state(t):
                return 2*np.exp(-rate*(1-t))
            def exposure(t):
                return -2*np.expm1(-rate*(1-t))/rate if rate else 2*(1-t)
            for label, function in (("end_range_K", state), ("integral_range_K_s", exposure)):
                central = quad(function, .125, .625)[0]
                ends = quad(function, 0., .375)[0]+quad(function, .875, 1.)[0]
                np.testing.assert_allclose(row[label][0], sorted([central, ends]),
                                           rtol=0., atol=2e-14)
        s.update(max_rate_per_s=[1.])
        with self.assertRaisesRegex(ValueError, "cannot be attained"):
            os_physics.solve(case)
        s.update(offsets_s=[.5])
        lo, hi = os_physics.solve(case)["history"][0]["end_range_K"][0]
        self.assertEqual(lo, hi)

    def test_rounded_reciprocal(self):
        from os_physics.thermal_pulses import _rate_mix
        # Stored 1/6 lies strictly below the minimum mean for density <= 3.
        with self.assertRaisesRegex(ValueError, "cannot be attained"):
            _rate_mix([0], [1], [1/6], [3])
        _, mix = _rate_mix([0], [1], [np.nextafter(1/6, 1.)], [3])
        self.assertGreater(mix[0], 0.)
