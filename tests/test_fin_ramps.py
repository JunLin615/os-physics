import math
import unittest

import numpy as np

from benchmarks.fin_ramps import compare, integrate
from os_physics.fin_switch import ramp_response, window_response


class FilterDrift(unittest.TestCase):
    def test_constant_and_exact_linear_gain(self):
        windows = [(-1., 0.), (0., 1.), (1., 2.)]
        setting = (2., .4)
        fixed = window_response(.3, windows, [], [setting])
        self.assertEqual(fixed, ramp_response(.3, windows, [0.], [setting], 3))
        np.testing.assert_allclose(
            fixed, ramp_response(.3, windows, [0., 1.], [setting]*2, 7), atol=1e-15, rtol=0)
        # For gain t+2 over [0,1], the particular solution is
        # exp(st) * ((t+2)/q - tau/q²), q=1+s*tau.
        s = 2j*math.pi
        tau = .4
        q = 1+s*tau
        expected = 1/(s*q) + tau**2/q**2*(1-math.exp(-1/tau))
        result = ramp_response(1., windows, [0., 1.], [setting, (3., tau)], 512)
        self.assertLess(abs(result[1]-expected), 1e-6)

    def test_adjacent_ramps_and_overlaps(self):
        windows = [(.5, 2.), (-.2, .3), (-.2, 2.), (.3, .5)]
        knots = [0., .3, .6]
        settings = [(1., .3), (2., .1), (.8, .7)]
        response = np.array(ramp_response(.5, windows, knots, settings, 1024))
        for z in (1., 1j):
            values = integrate(.5, windows, knots, settings, z)
            np.testing.assert_allclose((response*z).real, values, atol=1e-6, rtol=0)
        a, b, c, d = response
        self.assertAlmostEqual(c*2.2, a*1.5+b*.5+d*.2)

    def test_input_domain(self):
        for knots, values, n in [
            ([], [], 1), ([0.], [], 1), ([1., 0.], [(1., 1.)]*2, 3),
            ([0.], [(1., 0.)], 1), ([0.], [(0., 1.)], 1),
            ([0.], [(1., 1.)], True), ([0.], [(1., 1.)], 0),
            ([0., math.inf], [(1., 1.)]*2, 1),
            ([1., math.nextafter(1., 2.)], [(1., .1), (1., .4)], 2),
        ]:
            with self.assertRaises(ValueError):
                ramp_response(.5, [], knots, values, n)

    def test_timing_and_loading(self):
        runs = compare()
        self.assertEqual(len(runs), 2)
        for run in runs:
            self.assertEqual(len(run["target_ac_K"]), 12)
            fits = run["fits"]
            errors = [fits[f"ramp_{n}"]["fixed_max_uK"] for n in (8, 32, 128, 512)]
            self.assertLess(errors[-1], .001)
            for coarse, fine in zip(errors, errors[1:]):
                self.assertLess(fine, coarse/10)
            for key in ("early", "late", "step", "static_lead", "no_lead"):
                self.assertGreater(fits[key]["fitted_max_uK"], 1.)
                self.assertLess(fits[key]["fitted_max_uK"], fits[key]["fixed_max_uK"])
            for key in ("static_lead", "no_lead"):
                self.assertGreater(fits[key]["span_max_uK"], 1.)
                self.assertGreater(fits[key]["bead_max_uK"], 1.)
