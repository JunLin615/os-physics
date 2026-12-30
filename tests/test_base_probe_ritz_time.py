import unittest

from mpmath import mp
import numpy as np

from benchmarks.base_probe_ritz_time import ramp, study


class ConfluentTime(unittest.TestCase):
    def test_poles_against_state_exponential(self):
        ctx = mp.clone()
        ctx.dps = 50
        for c, lag in [(1, 3), (4, 3), (5, 4), (4, 2)]:
            # Complex, critical, lag on one pole, lag on both poles.
            system = ctx.matrix([[0, 1, 0, 0, 0, 0], [-4, -c, 0, 0, 1, 0],
                                 [lag, 0, -lag, 0, 0, 0], [0, 0, 1, 0, 0, 0],
                                 [0, 0, 0, 0, 0, 1], [0, 0, 0, 0, 0, 0]])
            actual = ramp(ctx, ctx.mpf(4), ctx.mpf(c), ctx.one/lag)
            self.assertLess(abs(actual(ctx.one)-ctx.expm(system)[3, 5]), ctx.mpf("1e-45"))
            self.assertEqual(actual(-1), 0.)
            step = ramp(ctx, ctx.mpf(4), ctx.mpf(c), ctx.one/lag, step=True)
            self.assertLess(abs(step(ctx.one)-ctx.expm(system)[3, 4]), ctx.mpf("1e-45"))

    def test_witness(self):
        row = study(1, offsets=(0., .07), digits=30, per_ms=10)
        for key in ("direct_minus_reference_m", "grid_minus_reference_m"):
            self.assertLess(np.max(np.abs(row[key])), 1e-14)
        with self.assertRaises(ValueError):
            study(1, offsets=(-.003,))
