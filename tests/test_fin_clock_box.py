import unittest
import numpy as np

from benchmarks.fin_memory import clock_box
from benchmarks.fin_causal import integrals


class ClockScale(unittest.TestCase):
    def test_scaled_physics(self):
        # Compare finite time mass and moment of the semi-infinite kernel.
        t = np.array([0., .25, 1., 7., 31., 120.])
        for s in (.997, 1.005):
            for k, r in ((12., .93), (17., 1.06)):
                d = .006*np.sqrt(15*r/k)
                a = r*15/(8030*502)
                physical = integrals(t*s, d, a)
                virtual = integrals(t, d, a*s)
                np.testing.assert_allclose(physical[0], virtual[0], atol=1e-14)
                np.testing.assert_allclose(physical[1], virtual[1]*s, atol=1e-14)

    def test_envelope(self):
        args = dict(k_range=[12,18], loss=[.9,1.1], skew_s=.01, mismatch_s=.1,
                    lag_s=2., slew=.4, curvature=.05, reference_K_s=.001)
        box, rate = clock_box(args, [.98,1.01], .01)
        for s in (.98,1.,1.01):
            self.assertLessEqual(box["k_range"][0], 12*s)
            self.assertGreaterEqual(box["loss"][1], 1.1*s)
            self.assertGreaterEqual(box["lag_s"], 2/s)
            self.assertGreaterEqual(box["slew"], .4*s)
            self.assertGreaterEqual(box["curvature"], .05*s**2)
            self.assertGreaterEqual(box["reference_K_s"], .001*s)
            self.assertGreaterEqual(rate*3+box["far_K"], .01*(3*s+.01)-1e-16)
        for scale in ([0,1], [2,1], [1,np.inf]):
            with self.assertRaises(ValueError):
                clock_box(args, scale, None)
        with self.assertRaises(ValueError):
            clock_box(dict(args, near_width_s=.1), [1,1], None)

    def test_local_loss_integral(self):
        from benchmarks.fin_memory import M, loss_remainder
        # For each fixed distance, chord minus exact mass is positive,
        # so its integral norm is just the difference in steady gains.
        for a, b in ((.003,.004), (.007,.008), (.01,.02), (.04,.06)):
            low, high = .8991, 1.001
            local = loss_remainder(low, high, (a,b))
            self.assertLessEqual(local, loss_remainder(low, high))
            for d in np.linspace(a,b,7):
                r = np.linspace(low,high,101)
                mass = np.exp(-M*d*np.sqrt(r))
                chord = np.linspace(mass[0],mass[-1],len(mass))
                self.assertLess(max(chord-mass), local)
        with self.assertRaises(ValueError):
            loss_remainder(.9,1.,(.008,.007))
