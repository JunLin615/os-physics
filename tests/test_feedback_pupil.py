import unittest

from mpmath import mp
import numpy as np

from benchmarks.feedback_pupil import area_budget, quadrature, tangents
from benchmarks.feedback_temperature import spatial_range


class Pupil(unittest.TestCase):
    def test_triangle_moment(self):
        ctx = mp.clone()
        ctx.dps = 50
        for fan in (False, True):
            rule = list(quadrature(ctx, 5, fan))
            value = ctx.fsum(b[0]**3*b[1]**2*w for b, w in rule)/ctx.fsum(w for _, w in rule)
            self.assertLess(abs(value-ctx.mpf(1)/210), ctx.mpf("1e-46"))

    def test_axial_curve(self):
        vertices = np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.]])
        x = np.array([0., 1., 0., .5, .5, 0.])
        change = np.outer(.1*x**2, [0, 0, 1])
        t, d = tangents(vertices, np.zeros_like(change), change)
        np.testing.assert_allclose(d[:, 0, 2], [0., .2, 0.])
        np.testing.assert_allclose(d[:, 1], 0.)
        bound = area_budget(t, d, [0]*3)
        self.assertAlmostEqual(bound, 2*.02/.98)
        self.assertEqual(area_budget(t, d*0., [1]*3), 0.)
        with self.assertRaises(ValueError):
            area_budget(t*0, d, [0]*3)
        with self.assertRaises(ValueError):
            area_budget(t, d*10., [0]*3)

    def test_area_is_fixed_at_nominal(self):
        row = dict(mean_r=[[1., 0.]], nominal_r=[1., 0.], gain_imag=[0]*3, chord_error=0.)
        out = spatial_range(row, .01, area_allowance=.03)
        self.assertAlmostEqual(out["shift_range_rad"][1], np.arcsin(.04)+np.arcsin(.01))
        self.assertIn("unresolved", spatial_range(row, .01, area_allowance=1.))
