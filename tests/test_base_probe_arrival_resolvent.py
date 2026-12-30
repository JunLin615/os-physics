import unittest

import numpy as np
from scipy.integrate import quad_vec
from scipy.linalg import schur

from benchmarks.base_probe_arrival_resolvent import C, K, R, S, cover, study, transfer, weight


class Resolvent(unittest.TestCase):
    def test_fourier_response_and_unbounded_frequency(self):
        self.assertAlmostEqual(C.sum(), .5)
        x = np.array([.1, 1., 2., 4.5, 10.])
        ramp, _ = quad_vec(lambda t: (1-t)*np.exp(1j*x*t), 0., 1.)
        extra, _ = quad_vec(lambda t: (C @ (K*np.exp(-K*t)))*np.exp(-1j*x*t), 0., 100.)
        np.testing.assert_allclose(transfer(x), ramp-extra, rtol=0., atol=1.e-11)
        grid = np.geomspace(.001, 1.e5, 32179)
        parts, correction = cover()
        self.assertLess(max(abs(transfer(grid))*weight(grid)/grid), parts.max())
        self.assertLess(parts.max(), .541)
        self.assertTrue(0 < correction < 1.e-40)

    def test_variational_spectral_bound(self):
        # Diagonal form-domain minimization against random trial lifts.
        rng = np.random.default_rng(22)
        x = rng.random(100)*30
        direction = rng.normal(size=len(x))
        minimum = np.sum((x*direction)**2/(S**2+x*x))
        best = direction*S*S/(S*S+x*x)
        for test in (best, direction, direction*0):
            score = np.sum((test-direction)**2+(x*test/S)**2)
            self.assertLessEqual(minimum, score+1.e-12)

    def test_decaying_depth_modes(self):
        A, B = 1/(640*R**2), 1/(1600*R**2)
        result = study()
        for d in result["delta2"]:
            # State g,H,g',H'. Independently pick its stable invariant subspace.
            matrix = np.array([[0., 0., 1., 0.], [0., 0., 0., 1.],
                               [A+d, 0., 0., -d], [0., B, 1., 0.]])
            _, vectors, count = schur(matrix, sort="lhp")
            self.assertEqual(count, 2)
            initial = vectors[:, :2] @ np.linalg.solve(vectors[:2, :2], [1., 0.])
            p = np.sqrt(B*(A+d))
            self.assertAlmostEqual(-initial[2], np.sqrt(A+B+2*p)*p/(B+p))
        self.assertLess(result["tangent_upper_m"][1], 2.65e-15)
        self.assertGreater(study(count=100)["tangent_upper_m"][1], 2.76e-15)
        with self.assertRaises(ValueError):
            study(count=0)
