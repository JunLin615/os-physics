import unittest

import numpy as np
from scipy.sparse import csr_matrix

from benchmarks.fixture_dynamic import advance, excursions, rest


class Damping(unittest.TestCase):
    def test_contact_is_not_damped_and_retry_is_pure(self):
        state = dict(free=np.array([0]), B=csr_matrix([[1.]]), volume=csr_matrix([[1.]]),
                     initial=np.zeros(1), gaps=np.array([.1]), springs=np.array([3.]),
                     bilateral=np.array([False]), active=np.array([False]),
                     bulk=csr_matrix([[1.]]), force=np.array([4.]))
        previous = rest(state)
        for _ in range(2):
            # v=2u, a=4u. 2a + 2v + u + 3(u-.1) = 4
            (_, v, _, _), x, row = advance(state, previous, state, 2., 1.,
                                             alpha_per_s=.5, beta_s=1.)
            self.assertAlmostEqual(x[0], 4.3/16)
            self.assertAlmostEqual(row["damping_W"], 2*v[0]**2)
            self.assertLess(row["residual_N"], 1e-12)
            self.assertEqual(row["switched"], 1)
        with self.assertRaises(ValueError):
            advance(state, previous, state, 2., 1., beta_s=-1.)

    def test_hidden_interpolated_opening_and_closure(self):
        start = np.array([1., -1., 1., -1., -1., 1.])
        end = np.array([1., -1., 1., 1., -1., 1.])
        rate = np.array([-5., 5., -2., 2., 5., 0.])
        both = np.array([False]*4+[True, False])
        self.assertEqual(excursions(start, end, rate, both), 2)
