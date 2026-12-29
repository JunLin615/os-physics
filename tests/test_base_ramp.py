import unittest

import numpy as np
from scipy.linalg import expm

from benchmarks.base_joint import audit, mode


class Ramp(unittest.TestCase):
    def test_augmented_generator(self):
        for w2 in (4000., 12000.):
            response, limit = mode(w2, -20, 4, .001)
            for tau in (.005, .012):
                # State = displacement, velocity, filtered signal, acceleration, one.
                A = np.array([[0, 1, 0, 0, 0],
                              [-w2, -4-.001*w2, 0, -2.5, 0],
                              [1/tau, 0, -1/tau, 0, 0],
                              [0, 0, 0, 0, -20],
                              [0, 0, 0, 0, 0]])
                for t in np.linspace(0, .1, 13):
                    x = expm(A*t) @ [0, 0, 0, 1, 1]
                    self.assertAlmostEqual(response(t, tau), x[2], places=14)
                    self.assertAlmostEqual(response(t, 0), x[0], places=14)
                    self.assertLessEqual(abs((A @ x)[1]), limit+1e-12)

    def test_convergence_at_fixed_clock(self):
        def error(n):
            out = audit(n, slope_m_s3=-20, mass_per_s=4, stiffness_s=.001,
                        offset_s=0., ppm=0.)
            return abs(out["total"]["max"]["strain"])
        self.assertLess(error(128), error(32)/10)
        with self.assertRaises(ValueError):
            audit(mass_per_s=200)
