from fractions import Fraction as Q
import unittest

import numpy as np
from scipy.sparse import eye

from benchmarks.replay_gap_liftoff import refine, study


class LiftOff(unittest.TestCase):
    def test_uniform_pressure(self):
        # K=I. Build f for a unit normal displacement at every node,
        # half a metre of compression. P2 pressure loads only edge nodes.
        k = eye(18, format="csr")
        f = np.tile([.6, .8, 0.], 6)
        f[9:] *= 1.5
        result = refine(k, f, k, [list(range(6))], 30000., Q(1, 2), 1, 3)
        self.assertEqual(result["active_share"][1], 1.)
        self.assertGreater(result["active_share"][0], .999)
        np.testing.assert_allclose(result["compression_N"], [1.5, 1.5], rtol=1.e-14)

    def test_open_trace(self):
        k = eye(18, format="csr")
        row = refine(k, np.zeros(18), k, [list(range(6))], 1., Q(1), 1, 0)
        self.assertLess(row["active_share"][1], 1.e-20)
        self.assertLess(row["compression_N"][1], 1.e-20)
        with self.assertRaises(ValueError):
            study(1.5)
