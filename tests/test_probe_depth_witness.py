import unittest

from benchmarks.probe_depth_witness import study, value
from benchmarks.probe_lag_transfer import transfer


class VerifiedLimits(unittest.TestCase):
    def test_nominal_independent_projection(self):
        ref = transfer(dict(leaves=[]), 64, .75, 128, 32)
        both = [value(1/64, .75, t, 128, 32) for t in (.0025, .0045)]
        central, radius = [.75*a+.25*b for a, b in zip(*both)]
        self.assertAlmostEqual(central, sum(ref["nominal_K"])/2, places=12)
        self.assertAlmostEqual(radius, ref["series_tail_K"], places=12)

    def test_unknown_and_low_resolution(self):
        self.assertIn("unresolved", study(levels=0))
        result = study(axial=64, transverse=16)
        self.assertFalse(result["opposite"])
        self.assertEqual([row["sign"] for row in result["trials"]], [0, 0])
        for row in result["trials"]:
            self.assertEqual(len(row["calibration"]["runs"]), 2)

    def test_repeated_poles_against_augmented_ode(self):
        import numpy as np
        from mpmath import mp
        ctx = mp.clone()
        ctx.dps = 50
        from benchmarks.probe_depth_witness import pulse_gain
        for b in (2., 222., 400.):
            rates = np.array([b*.9999999, np.nextafter(b, 0.), b, np.nextafter(b, np.inf), b*1.0000001])
            for a, gain in zip(rates, pulse_gain(rates, 1/b), strict=True):
                # States: source, thermal mode, sensor, accumulated sensor output.
                matrix = ctx.matrix([[0., 0., 0., 0.], [a, -a, 0., 0.],
                                   [0., b, -b, 0.], [0., 0., 1., 0.]])
                state = ctx.expm(matrix*ctx.mpf(".09"))[:, 0]
                state[3] = 0.
                step = ctx.expm(matrix*ctx.mpf(".01"))
                state = step*state
                state[0] = 0.
                self.assertAlmostEqual(gain, float((step*state)[3]/ctx.mpf(".02")), places=12)
