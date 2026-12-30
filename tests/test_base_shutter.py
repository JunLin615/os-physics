from importlib.util import find_spec
import unittest

import numpy as np
from scipy.sparse import csr_matrix

from benchmarks.base_shutter import _trace, average, real, study, taylor


class Gate(unittest.TestCase):
    def test_corner(self):
        # Integrate a ramp starting at 0.5 s through both gate ends.
        knots, trace = average(np.array([0., .5, 1.]), lambda t: .5*np.maximum(t-.5, 0.)**2, .2)
        np.testing.assert_allclose(knots, [.1, .4, .6, .9])
        np.testing.assert_allclose(trace([.3, .5, .8]), [0., .025, .3])
        with self.assertRaises(ValueError):
            trace([.95])
        with self.assertRaises(ValueError):
            average(knots, np.zeros_like, 0.)

    def test_constant_acceleration(self):
        times = np.array([0., 1.])
        drive = np.array([[-2.], [-2.]])
        grid = np.array([.2, .6, .95])
        tau = .1
        # Unit mass, zero stiffness. Filter the exact displacement t².
        expected = grid**3/3-tau*grid**2+2*tau**2*(grid+tau*np.expm1(-grid/tau))
        args = np.ones((1, 1)), np.ones(1), times, drive, 0., tau
        _, integral = _trace(csr_matrix([[1.]]), csr_matrix([[0.]]), *args, integrate=True)
        series = taylor(np.zeros((1, 1)), *args, grid, .02, 16, integrate=True)
        np.testing.assert_allclose(series, expected, atol=1e-15, rtol=0.)
        np.testing.assert_allclose(integral(grid), expected, atol=1e-12, rtol=0.)

    @unittest.skipUnless(find_spec("skfem") and np.finfo(real).nmant > 52,
                         "requires scikit-fem and extended precision")
    def test_unequal(self):
        row = study(1, widths_s=(.002, .00025))
        self.assertAlmostEqual(row["sensors"]["second"]["coverage"], .5)
        for key in ("minimum", "maximum"):
            edge = row[key]
            self.assertAlmostEqual(edge["witness_rad"], edge["taylor_rad"], delta=1e-14)
            lo, hi = edge["independent_range_rad"]
            self.assertLessEqual(lo, edge["independent_taylor_rad"])
            self.assertGreaterEqual(hi, edge["independent_taylor_rad"])
