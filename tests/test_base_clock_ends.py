import unittest

import numpy as np

from benchmarks.base_gate_rate import gate_ends
from benchmarks.base_shutter import partition


class WindowEnds(unittest.TestCase):
    def test_clock_integral(self):
        cuts = np.array([0., .006, .018, .030])
        widths = np.array([.003, .009])
        knots = np.array([0., .03])
        result = partition([(knots, lambda t: t**2/2)]*2, widths, 1e-20, 4, 2000.)
        for x, y in ((-2000., 2000.), (2000., -2000.), (850., 700.), (-300., -1200.)):
            rates = np.array([x, y, -x/2-y])
            mapped = .0003+np.r_[0., np.cumsum(np.diff(cuts)*(1+rates*1e-6))]
            values = []
            for i, t in enumerate((.0065, .0145)):
                actual = gate_ends(i, np.interp(t, cuts, mapped), widths[i], rates)
                expected = np.interp(t+np.array([-.5, .5])*widths[i], cuts, mapped)
                np.testing.assert_allclose(actual, expected, atol=1e-17, rtol=0.)
                values.append(expected.mean())
            value = values[0]-values[1]
            self.assertLessEqual(result["minimum"]["range_rad"][0], value)
            self.assertGreaterEqual(result["maximum"]["range_rad"][1], value)
        for row in result["rows"]:
            for name in ("minimum", "maximum"):
                point = row[name]
                a, b = np.mean(point["endpoints_s"], axis=1)
                self.assertAlmostEqual(point["witness_rad"], a-b, places=14)
                for axis in row["axes"]:
                    witness = axis[name]
                    self.assertAlmostEqual(witness["witness_rad"],
                                           np.mean(witness["endpoints_s"]), places=14)
