import unittest

from mpmath import mp
import numpy as np

from benchmarks.base_probe_arrival import ACC, TAU, TICKS
from benchmarks.base_probe_arrival_aperture import GATES_US
from benchmarks.base_probe_arrival_patch import average, narrow, study
from benchmarks.base_probe_arrival_plane import line


class Patch(unittest.TestCase):
    def test_cross_element_integration(self):
        x = line(.1, 8, 4)[0]
        for r in (.00001, .02):
            w = average(8, 4, .05, r)
            self.assertAlmostEqual(w.sum(), 1.)
            self.assertAlmostEqual(w @ abs(x-.05), r/2)
            # At r=10 µm the signed quartic terms have 1-norm 2.59e9.
            # Check the dot product against the scale of those terms.
            q = ((x-.05)/r)**4
            scale = abs(w) @ q
            self.assertLess(abs(w @ q-.2), 64*np.finfo(float).eps*scale)
            if r == .02:
                self.assertAlmostEqual(w @ q, .2, places=13)
        with self.assertRaises(ValueError):
            average(4, 3, .001, .002)

    def test_narrow_gates_against_high_precision_primitives(self):
        ctx = mp.clone()
        ctx.dps = 45
        tau = ctx.mpf(str(TAU))
        for drive in ACC:
            def area(t, w):
                total = prev = 0
                for j, start in enumerate(TICKS[:-1]):
                    s = ctx.mpf(str(t))/10**6-ctx.mpf(start)/10000
                    slope = ctx.mpf(drive[j+1]-drive[j])*1000/(TICKS[j+1]-start)
                    decay = ctx.exp(-s/tau)
                    c = (ctx.cos(w*s)+w*tau*ctx.sin(w*s)-decay)/(1+(w*tau)**2)
                    ramp = s*s/2-tau*s+tau*tau*(1-decay)
                    total += (slope-prev)*(ramp-(1-decay-c)/w**2)/w**2
                    prev = slope
                return total

            omega = [73, 550, 31000, 192713]
            expected = [[float((area(b, w)-area(a, w))*10**6/(ctx.mpf(str(b))-ctx.mpf(str(a))))
                         for w in omega] for a, b in GATES_US]
            np.testing.assert_allclose(narrow(np.array(omega, float), drive),
                                       expected, rtol=1e-10, atol=1e-22)

    def test_affine_patch_and_degree_change(self):
        affine = study(cells=2, order=1, axial=5)
        np.testing.assert_allclose(affine["area_minus_centre_m"], 0., atol=1e-19)
        low = study(2, 3, 6)
        high = study(2, 3, 6, extra=30)
        np.testing.assert_allclose(high["volume_m"], low["volume_m"], atol=1e-18)
        self.assertGreater(low["error_floor_m"][0], 0.)

    def test_tent_moments_and_component(self):
        x = line(.1, 5, 3)[0]
        centre, r = .053, .018
        w = average(5, 3, centre, r, tent=True)
        self.assertAlmostEqual(w.sum(), 1.)
        self.assertAlmostEqual(w @ (x-centre), 0.)
        self.assertAlmostEqual(w @ ((x-centre)/r)**2, 1/6)
        self.assertAlmostEqual(w @ ((x-centre)/r)**3, 0.)
        out = study(2, 1, 4, tangent=True)
        self.assertEqual(out["axis"], "y")
        self.assertTrue(out["tent_y"])
        np.testing.assert_allclose(out["area_minus_centre_m"], 0., atol=1e-17)
