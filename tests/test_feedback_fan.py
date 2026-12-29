import unittest

import numpy as np
from scipy.integrate import quad
from scipy.special import erf

from benchmarks.feedback_coherent import average, fan_rule, rule


class Gaussian(unittest.TestCase):
    def test_tapered_centroid(self):
        # Integrate y analytically on x+y<=1 for taper 3x.
        a, c = .13, 1/3
        expected = quad(lambda x: 3*x*np.exp(-((x-c)/a)**2)*a*np.sqrt(np.pi)*(
            erf((1-x-c)/a)+erf(c/a)), 0, 1)[0]
        for method in rule, fan_rule:
            b, m = method(32, [0, 1, 0])
            spot = np.exp(-np.sum(((b[:, 1:]-c)/a)**2, axis=1))
            self.assertAlmostEqual(m @ spot, expected, places=11)

    def test_construct_boundary(self):
        m, a = np.array([.75, .25]), np.array([-1., 1.])
        row = average(m, np.zeros(2), a, relative_error=.1, common_error=.3)
        self.assertAlmostEqual(row["phase_half_width_rad"], np.pi/6)
        z = np.exp(1j*np.pi/3)
        shifted = m @ (a*(1-.3*z)+.1*z)
        self.assertAlmostEqual(abs(np.angle(shifted/(-.5))), np.pi/6)
        self.assertIn("unresolved", average(m, np.zeros(2), a, common_error=1))
        for x in [-.1, np.inf, np.nan]:
            with self.assertRaises(ValueError):
                average(m, np.zeros(2), a, common_error=x)
