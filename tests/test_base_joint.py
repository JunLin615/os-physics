import unittest

import numpy as np
from scipy.integrate import quad

from benchmarks.base_joint import audit


def independent(count, point):
    """Newmark phase advance for a constant step, then direct convolution."""
    h = .1/32
    knots = np.arange(33)*h
    omega = np.sqrt([4000., 12000.])
    phase = 2*np.arctan(omega*h/2)
    weights = -1.25/omega**2
    discrete = (1-np.cos(np.outer(np.arange(33), phase))) * weights
    continuous = (1-np.cos(np.outer(knots, omega))) * weights
    n = count-1
    values = np.zeros(5)
    for sign, lag, delay in ((-1, .005, 0.), (1, .012, .006)):
        for t in np.array([.01, .03, .05])+delay:
            drift = quad(lambda s: point["rates_ppm"][np.searchsorted([.02, .03, .05], s)],
                         .03, t, points=[.02, .03, .05])[0]*1e-6
            at = t+point["offset_s"]+drift

            def convolve(end, f):
                return quad(lambda s: np.exp((s-end)/lag)*f(s)/lag, 0., end,
                            points=knots, epsabs=1e-15)[0]

            def raw(s):
                return weights*(1-np.cos(omega*s))

            a, b = [convolve(at, lambda s: np.interp(s, knots, x))
                    for x in (discrete[:, :n].sum(axis=1), continuous[:, :n].sum(axis=1))]
            c = convolve(at, lambda s: raw(s)[:n].sum())
            d = convolve(at, lambda s: raw(s).sum())
            e = convolve(t, lambda s: raw(s).sum())
            values += sign*np.array([a,b,c,d,e])/3
    return values


class JointBound(unittest.TestCase):
    def test_phase_and_quadrature(self):
        for count in (2, 3):
            out = audit(32, count)
            for point in (out["total"]["min"], out["total"]["max"],
                          dict(offset_s=-.00021, rates_ppm=[-150., 1270., -1711., 33.])):
                a, b, c, d, e = independent(count, point)
                self.assertAlmostEqual(e, out["nominal_strain"], places=14)
                if "strain" in point:
                    self.assertAlmostEqual(a-e, point["strain"], places=14)
                for key, value in zip(("integration", "interpolation", "truncation", "clock",
                                       "numerical", "total"), (a-b, b-c, c-d, d-e, a-d, a-e)):
                    row = out["terms"].get(key) or out[key]
                    low, high = row["enclosure"]
                    self.assertTrue(low-1e-15 <= value <= high+1e-15, key)

    def test_refinement(self):
        coarse = audit(16)
        self.assertEqual(coarse["decision"], "unresolved")
        self.assertGreater(coarse["total"]["max"]["strain"], 1e-6)
        self.assertLess(abs(coarse["total"]["min"]["strain"]), 1e-6)
        fine = audit(32, tolerance=.83e-6)
        self.assertEqual(fine["decision"], "within")
        self.assertGreater(fine["separate_sum"][1], fine["tolerance"])
        self.assertEqual(audit(32, 2)["decision"], "exceeds")
        fixed = audit(32, offset_s=0., ppm=0., cuts_s=[])
        self.assertEqual(fixed["total"]["bound"], 0.)
        np.testing.assert_allclose(fixed["numerical"]["enclosure"], fixed["total"]["enclosure"])

    def test_invalid(self):
        for kwargs in (dict(steps=0), dict(panels=0), dict(count=1), dict(offset_s=.011),
                       dict(ppm=1e6), dict(tolerance=np.nan), dict(cuts_s=[.05, .03])):
            with self.assertRaises(ValueError):
                audit(**kwargs)
