"""Independent translated aperture moments in high precision."""
import unittest

from mpmath import mp

from benchmarks.base_probe_aperture_residues import weights


class ApertureMoments(unittest.TestCase):
    def test_piecewise(self):
        ctx = mp.clone()
        ctx.dps = 60
        nodes = [ctx.mpf(50)*i/3 for i in range(7)]
        for c in (0, 49, 50, 51, 100):
            for w in (0, 4) if c not in (0, 100) else (0,):
                row = weights(ctx, "Q3", c, w)
                value = ctx.fdot(row, [x**3 for x in nodes])
                self.assertLess(abs(value-(c**3+c*w*w/4)), 1e-50)
        self.assertLess(abs(ctx.fdot(weights(ctx, "Q3", 50, 4), [abs(x-50) for x in nodes])-1),
                        1e-55)

    def test_global(self):
        ctx = mp.clone()
        ctx.dps = 60
        for c in (48, 50, 54, 89):
            for w in (0, 4):
                row = weights(ctx, "Ritz", c, w)
                y = ctx.mpf(c)/50-1
                span = ctx.mpf(w)/50
                fourth = y**4+y*y*span**2/2+span**4/80
                self.assertLess(abs((8*row[4]+20*row[2]+7)/35-fourth), 1e-55)

    def test_outside(self):
        with self.assertRaises(ValueError):
            weights(mp, "Q3", 99, 4)
