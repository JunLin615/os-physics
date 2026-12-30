import unittest

import numpy as np
from scipy.linalg import expm
from scipy.sparse import csr_matrix

from benchmarks.fixture_mass_contour import check, contrast, modal_system, scan


class FrozenMass(unittest.TestCase):
    def setUp(self):
        self.mass = np.array([[2., .1], [.1, 1.]])
        self.bulk = np.array([[3., -1.], [-1., 1.]])
        self.k = self.bulk+np.array([[1., 2.], [2., 4.]])
        self.load, self.probe = np.array([1., 2.]), np.array([2., -1.])
        self.system = modal_system(*map(csr_matrix, (self.mass, self.k, self.bulk)),
                                   self.load, self.probe)

    def test_complex_resolvent(self):
        s = 3.+4.j
        for beta in (0., .73):
            matrix = self.k+s*beta*self.bulk+s*s*self.mass
            undamped = np.linalg.solve(matrix, self.load)
            damped = np.linalg.solve(matrix+s*.25*self.mass, self.load)
            target = self.probe @ (damped-undamped)/(2*s**3)
            self.assertAlmostEqual(contrast(self.system, 2., .25, beta)(s), target, places=16)
            self.assertEqual(contrast(self.system, 2., 0., beta)(s), 0.)

    def test_integrated_state(self):
        def integral(t, alpha):
            # displacement, velocity, integral, time, constant
            a = np.zeros((7, 7))
            a[:2, 2:4] = np.eye(2)
            a[2:4, :2] = -np.linalg.solve(self.mass, self.k)
            a[2:4, 2:4] = -np.linalg.solve(self.mass, alpha*self.mass+.7*self.bulk)
            a[2:4, 5] = np.linalg.solve(self.mass, self.load/2.)
            a[4, :2], a[5, 6] = self.probe, 1.
            return expm(t*a)[4, 6]

        start, end = .31, 1.6
        expected = sum(sign*(integral(end, a)-integral(start, a))
                       for sign, a in ((1, .25), (-1, 0.)))/(end-start)
        row, = scan(self.system, 2., (start, end), .25, [.7], [24], 14.)
        self.assertAlmostEqual(expected, row["contour"][0]["mean_nrad_K"], places=10)

    def test_invalid(self):
        for kw in (dict(betas=[]), dict(betas=[-.1]), dict(shift=np.nan),
                   dict(orders=[0]), dict(alpha=np.inf)):
            with self.assertRaises(ValueError):
                check(**kw)
