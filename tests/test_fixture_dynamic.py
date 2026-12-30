import unittest

import numpy as np
from scipy.sparse import csr_matrix

from benchmarks.fixture_dynamic import history
from benchmarks.fixture_inertia import follow


def setup(k, gap):
    return dict(free=np.array([0]), B=csr_matrix([[1.]]), volume=csr_matrix([[1.]]),
                initial=np.zeros(1), gaps=np.array([gap]), springs=np.array([k]),
                bilateral=np.array([False]), active=np.array([False]),
                bulk=csr_matrix([[1.]]), force=np.array([0.]))


class Stop(unittest.TestCase):
    def test_close_and_open(self):
        state = setup(3., .1)
        frames = [dict(bulk=state["bulk"], force=np.array([f])) for f in (1., -5.)]
        first, second = history(state, frames, 1., 2., 1)
        # At dt=1, 4u + u + 3(u-.1) = 1.
        self.assertAlmostEqual(first[0][0], 1.3/8)
        self.assertAlmostEqual(first[1]["stop_N"], 3*(1.3/8-.1))
        self.assertEqual(second[1]["stop_N"], 0.)
        self.assertEqual(second[1]["updates"], 2)
        with self.assertRaises(ArithmeticError):
            list(history(state, frames, 1., 2., 1, max_updates=1))

    def test_detached(self):
        state = setup(1., 100.)
        frames = [dict(bulk=state["bulk"], force=np.array([f])) for f in (1., -2.)]
        targets = [row["force"] for row in [state]+frames]
        values = list(follow(state["bulk"], state["volume"], targets, 2., 16))
        for (u, info), q in zip(history(state, frames, 1., 2., 16), values[1:], strict=True):
            self.assertLess(info["residual_N"], 1e-12)
            np.testing.assert_allclose(u, q, atol=1e-12)
