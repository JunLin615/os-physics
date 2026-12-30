from fractions import Fraction as F
from math import exp
import unittest

from benchmarks.panel_joint_readout import attenuation, bead_compliance, causal_costs


class DirectDecay(unittest.TestCase):
    def test_positive_mode_mixture_filtered_slope_and_lag_derivative(self):
        # Independent integral for two positive modes and exponential lag.
        from scipy.integrate import quad
        modes = ((.25, .03), (.75, .12))
        compliance = sum(w*t for w, t in modes)/.00205
        for t in (.001, .05, .2):
            lag = .004
            slopes = attenuation(t, lag, compliance)
            for k, bound in enumerate(slopes):
                def integrand(x):
                    return x**k*exp(-x)*sum(w*exp(-(t-lag*x)/tau) for w, tau in modes)
                actual = quad(integrand, 0., t/lag)[0]
                self.assertLessEqual(actual, bound)
                self.assertLessEqual(bound, 1)
        self.assertEqual(attenuation(0., lag, compliance), (1, 1))
        self.assertLess(bead_compliance(.51), 52)

    def test_late_start_and_visible_jump(self):
        timing = dict(lag_s=.003, jump_s=.02, cutoff_s=.05)
        radii = [F(1, 1000000)]*4+[0]
        args = ([.01, .02, .025, .05, .1], timing, .05, .01, radii, .00299)
        old = causal_costs(*args)
        new = causal_costs(*args, direct_contrast=.51)
        self.assertTrue(all(a <= b for a, b in zip(new, old)))
        self.assertLess(new[-1], old[-1])
        with self.assertRaises(ValueError):
            causal_costs(*args, direct_contrast=1.1)
