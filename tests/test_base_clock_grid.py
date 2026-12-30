import unittest

import numpy as np

from benchmarks.base_shutter import partition


class ClockGrid(unittest.TestCase):
    def test_clipped_cells(self):
        history = np.array([0., .03]), lambda t: -t**2/2
        widths = np.array([.003, .009])
        row = partition([history]*2, widths, 1e-20, 6, 2000., first_bins=6)
        self.assertEqual(len(row["rows"]), 34)
        for part in row["rows"]:
            for key in ("minimum", "maximum"):
                x, y, z = part[key]["rates_ppm"]
                self.assertAlmostEqual(x+2*y+2*z, 0.)
                self.assertLessEqual(abs(z), 2000.+1e-10)
                for v, name in ((x, "first_ppm"), (y, "middle_ppm")):
                    lo, hi = part[name]
                    self.assertLessEqual(lo-1e-10, v)
                    self.assertLessEqual(v, hi+1e-10)
        # Linear signals have extrema at the clock vertices. Integrate
        # directly using each channel's separately mapped endpoints.
        cuts = np.array([0., .006, .018, .03])
        values = []
        for x, y in [(-2, -1), (0, -2), (2, -2), (2, 1), (0, 2), (-2, 2)]:
            rates = np.array([x, y, -x/2-y])
            mapped = np.r_[0., np.cumsum(np.diff(cuts)*(1+rates*.001))]
            ends = [.0065, .0145]+np.array([[-.5], [.5]])*widths
            values.append(np.interp(ends, cuts, mapped).mean(axis=0))
        for key, op, other in (("minimum", min, max), ("maximum", max, min)):
            lo, hi = row[key]["range_rad"]
            exact = op(b-a for a, b in values)
            self.assertLessEqual(lo, exact)
            self.assertGreaterEqual(hi, exact)
            lo, hi = row[key]["independent_range_rad"]
            exact = op(b for a, b in values)-other(a for a, b in values)+op(-.002, .002)
            self.assertLessEqual(lo, exact)
            self.assertGreaterEqual(hi, exact)
