import unittest

import numpy as np

from benchmarks.base_shutter import partition


class IndependentClocks(unittest.TestCase):
    def test_opposite_rates(self):
        knots = np.array([0., .03])
        widths = np.array([.00025, .002])
        report = partition([(knots, lambda t: t**2/2)]*2, widths, 1e-20, 4, 2000.)
        # For a linear chord, gate width drops out. At y=1/2 the
        # feasible upper bound on x begins falling twice as fast.
        for key, sign, opposite in (("maximum", 1, "minimum"), ("minimum", -1, "maximum")):
            row = report[key]
            i, j = row["independent_witness_indices"]
            self.assertNotEqual(i, j)
            exact = -.008+sign*(.002+.002*(.00625+.01025))
            self.assertAlmostEqual(row["independent_witness_rad"], exact, places=14)
            lo, hi = row["independent_range_rad"]
            self.assertLessEqual(lo, exact)
            self.assertGreaterEqual(hi, exact)
            for k, index, kind in ((0, i, key), (1, j, opposite)):
                point = report["rows"][index]["axes"][k][kind]
                x, y, z = point["rates_ppm"]
                self.assertAlmostEqual(x+2*y+2*z, 0.)
                self.assertAlmostEqual(point["width_s"], widths[k]*(1+y*1e-6))
                center = .0065+.008*k+point["offset_s"]+1e-6*(.006*x+(.0005+.008*k)*y)
                self.assertAlmostEqual(point["sample_s"], center, places=14)
                self.assertAlmostEqual(point["witness_rad"], center, places=14)
