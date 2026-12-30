from fractions import Fraction as F
from math import exp
import unittest

from benchmarks.panel_joint_readout import calibration_clock_errors, static_products


class LogTime(unittest.TestCase):
    def test_uncovered_and_shielded_energies(self):
        self.assertEqual(static_products(.51), static_products(-.51))
        with self.assertRaises(ValueError):
            static_products(1.01)
        for c in (0., .51, .99, 1.):
            # Independent network: exterior trace plus two covered regions
            # with quadrature exact for the first two heater moments.
            import numpy as np
            x, w = np.polynomial.legendre.leggauss(2)
            y = np.concatenate([.275*(x+1), .75+.2*x, .975+.025*x])
            weights = np.tile(np.r_[.275*w, .2*w, .025*w]/2, 2)
            q = np.tile(2*y-1, 2)
            area = np.tile((y > .55) & (y < .95), 2)
            # z: four equal depth intervals, with the patch on the first two
            weights = np.r_[weights/2, weights/2]
            q = np.tile(q, 2)
            area = np.r_[area, np.zeros_like(area)]
            contact = area*np.repeat([1+c, 1-c, 0., 0.], 6)
            matrix = np.diag(np.r_[weights*(.05+.1*(~area)+contact), .01+weights@contact])
            matrix[:-1, -1] = matrix[-1, :-1] = -weights*contact
            inverse = np.linalg.inv(matrix)
            for key, product in static_products(c).items():
                load = np.r_[weights*q*(1 if key == "solid" else ~area), .1 if key == "bead" else 0.]
                actual = np.sqrt(inverse[-1, -1]*(load@inverse@load))
                self.assertLessEqual(actual, product)
                self.assertGreater(actual, product-1)

    def test_repeated_pole_near_log_derivative_maximum(self):
        fits = [dict(depth_contrast=.51)]
        rate = F(1, 10000)
        old, = calibration_clock_errors(fits, rate)
        new, = calibration_clock_errors(fits, rate, log_time=True)
        amplitude = static_products(.51)["solid"]
        value = lambda x: amplitude*(1-(1+x)*exp(-x))
        self.assertLess(abs(value(2)-value(2*(1-rate))), new["switch"][0])
        self.assertLess(new["switch"][0], old["switch"][0])
        self.assertEqual(new["final"][0], 2*new["switch"][0])
