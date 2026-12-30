from importlib.util import find_spec
import unittest

import numpy as np
from scipy.integrate import quad

from benchmarks.base_shutter import gate_modes, real, study


class ModalIntegral(unittest.TestCase):
    def test_triple_pole_after_reversal(self):
        # q''+2w q'+w² q = ramp, lag 1/w. The composite impulse response
        # is w t² exp(-w t)/2, with a repeated pole of multiplicity three.
        w, corner = 30., .04
        samples = np.array([.075, .035, .02, .075])
        width = .02
        args = (np.array([w**2]), np.ones(1), np.array([[0.], [.04], [-.02]]),
                np.array([0., corner, .1]), samples, 2*w, 1/w)
        actual, bounds = gate_modes(*args, width)

        def primitive(t):
            return quad(lambda u: .25*w*u**2*np.exp(-w*u)
                        *((t-u)**2-2*max(t-u-corner, 0.)**2),
                        0., t, points=[max(t-corner, 0.)], epsabs=1e-20)[0]

        def d7(t):
            z = w*t
            return .5*w**4*np.exp(-z)*(-z*z+10*z-20) if t > 0 else 0.

        for t, value in zip(samples, actual):
            a, b = t-width/2, t+width/2
            self.assertAlmostEqual(value, (primitive(b)-primitive(a))/width, delta=1e-17)
            derivative = (d7(b)-d7(a)-2*(d7(b-corner)-d7(a-corner)))/width
            self.assertGreaterEqual(bounds.min(), abs(derivative))
        for invalid in (0., .06, np.nan):
            with self.assertRaises(ValueError):
                gate_modes(*args, invalid)

    @unittest.skipUnless(find_spec("skfem") and np.finfo(real).nmant > 52,
                         "requires scikit-fem and extended precision")
    def test_shifted_windows(self):
        row = study(1, widths_s=(.00025, .002), time_guard_rad=1e-14)
        self.assertEqual(len(row["windows"]), 2)
        self.assertGreaterEqual(row["time_bound_rad"], 2e-14)
        self.assertLess(row["time_bound_rad"], 2.1e-14)
        for key in ("minimum", "maximum"):
            for p in ("", "independent_"):
                lo, hi = row[key][p+"time_adjusted_rad"]
                self.assertLess(lo, row[key][p+"taylor_rad"])
                self.assertGreater(hi, row[key][p+"taylor_rad"])
