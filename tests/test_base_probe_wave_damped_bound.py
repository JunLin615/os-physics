import unittest

import numpy as np
from scipy.linalg import expm

from benchmarks.base_probe_wave_damped_bound import ramp_cover, study


class Balanced(unittest.TestCase):
    def test_frequency_cover(self):
        x = np.geomspace(.0001, 1.e5, 14073)
        value = 2*(1-np.sinc(x/np.pi))*np.sqrt((1+(x/3)**2)*(9+x*x)/3)/x**2
        self.assertLess(max(value), ramp_cover())
        self.assertLess(ramp_cover(), .741)
        self.assertGreater(ramp_cover(32), ramp_cover())
        with self.assertRaises(ValueError):
            ramp_cover(0)

    def test_damped_transfer_including_real_poles(self):
        def state(x, drag):
            # Scaled displacement, velocity, acceleration drive, unit slope.
            step = expm(np.array([[0, x, 0, 0], [-x, -drag, 1., 0],
                                  [0., 0., 0., 1.], [0., 0., 0., 0.]]))
            midpoint = step[:, -1].copy()
            midpoint[2] -= 2
            return (step @ midpoint)[:2]

        for x in (.001, .5, 1., 4., 10., 40.):
            free = state(x, 0.)
            self.assertAlmostEqual(np.linalg.norm(free), 2*(1-np.sinc(x/np.pi))/x)
            for d in (.015, 2*x, 3.):
                residual = np.linalg.norm(state(x, d)-free)
                self.assertLess(residual*np.hypot(1., x/3), d*(1+4/3))

    def test_continuum_improvement(self):
        result = study()
        self.assertEqual(result["continued_m"][0], 0.)
        self.assertLess(result["continued_m"][-1], .462e-9)
        self.assertGreater(result["damping_allowance_m"][-1], .099e-9)
        self.assertTrue(np.all(np.array(result["combined_m"]) <= result["split_m"]))
