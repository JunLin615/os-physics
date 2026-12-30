import unittest

import numpy as np

from benchmarks.base_rates import bound
from benchmarks.base_shutter import partition


class MiddleRate(unittest.TestCase):
    def test_skew_range_and_witness(self):
        for a, b in ((-2000., -800.), (-900., 1100.), (0., 1000.), (500., 2000.)):
            row = bound([0., .03], lambda t: -t, middle_ppm=(a, b))
            for key, rate in (("minimum", a), ("maximum", b)):
                point = row[key]
                self.assertAlmostEqual(point["witness_rad"], .008*(1+rate*1e-6), places=14)
                x, y, z = point["rates_ppm"]
                self.assertAlmostEqual(y, rate)
                self.assertAlmostEqual(x+2*y+2*z, 0.)
                self.assertLessEqual(max(abs(x), abs(y), abs(z)), 2000.+1e-10)
        with self.assertRaises(ValueError):
            bound([0., .03], lambda t: -t, middle_ppm=(500., 2500.))

    def test_same_duration_law(self):
        # Difference of two means of -t². Sample independently in
        # (x,y,shift) and retain the shared factor in both gates.
        widths = np.array([.00025, .002])
        primitive = (np.array([0., .03]), lambda t: -t**3/3)
        row = partition([primitive]*2, widths, 1e-20, 5, 2000.)
        for part in row["rows"]:
            a, b = part["middle_ppm"]
            for y in np.linspace(a, b, 9)*1e-6:
                for x in np.linspace(-.002, .002, 9):
                    if abs(y+x/2) > .002:
                        continue
                    for dt in (-.001, 0., .001):
                        p = .0065+dt+.006*x+.0005*y
                        q = p+.008*(1+y)
                        value = q*q-p*p+(widths[1]**2-widths[0]**2)*(1+y)**2/12
                        self.assertLessEqual(part["minimum"]["range_rad"][0], value)
                        self.assertGreaterEqual(part["maximum"]["range_rad"][1], value)
            for name in ("minimum", "maximum"):
                edge = part[name]
                p, q = edge["samples_s"]
                u, v = edge["widths_s"]
                self.assertAlmostEqual(edge["witness_rad"], q*q-p*p+(v*v-u*u)/12, places=14)
                self.assertNotIn("independent_range_rad", edge)
