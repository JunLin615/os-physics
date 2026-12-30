import unittest

import numpy as np
from scipy.sparse import csr_matrix

from benchmarks.fixture_mass_time import check, march
from benchmarks.fixture_ramp_laplace import ramp


class IncrementalNewmark(unittest.TestCase):
    def test_nondiagonal_mass(self):
        m = csr_matrix([[2., .5], [.5, 1.]])
        k = csr_matrix([[3., -1.], [-1., 2.]])
        bulk = csr_matrix([[2., -1.], [-1., 2.]])
        alpha, beta = .23, .45
        damping = alpha*m+beta*bulk
        load, probe = np.array([1., 2.]), np.array([.3, -.1])
        gate = (.25, .73)

        def acceleration(x, u, v):
            return np.linalg.solve(m.toarray(), load*x-k @ u-damping @ v)

        operators = dict(mass=m, stiffness=k, bulk=bulk)
        out = march(operators, acceleration, probe, 2., gate, 11, alpha, beta, 1.e-13, 1)
        self.assertEqual(out["prefix_steps"], 5)
        self.assertEqual(out["evaluations"], 10)
        expected = ramp(m, k, damping, load, probe, 2., 11, gate)
        self.assertAlmostEqual(out["exposure"]["mean_nrad"], expected, places=15)

    def test_correction_limit(self):
        unit = csr_matrix([[1.]])
        operators = dict(mass=unit, bulk=unit, stiffness=unit)
        with self.assertRaisesRegex(ArithmeticError, "step 1 unresolved"):
            march(operators, lambda x, u, v: x-10.*u, np.ones(1), 1., (0., .7),
                  1, 0., 0., 1.e-12, 2)
        for kw in (dict(steps=[]), dict(beta=-1.), dict(limit=0), dict(tolerance=np.inf)):
            with self.assertRaises(ValueError):
                check(**kw)
