import unittest

import numpy as np

from benchmarks.fin_spatial import compare, spectral
from os_physics.fin import solve


class Spatial(unittest.TestCase):
    def test_changing_slopes(self):
        t = np.array([0., .2, .41, .8, 2., 3., 6.])
        a = np.array([.2, .1, 1., -2., 3., -4., .3])
        ref = solve(t, a, 1., .25, .4, .25, 0., 0., image_pairs=14)
        for n in (1, 2, 4, 16):
            result, tail = spectral(t, a, 1., .25, .4, .25, n)
            self.assertLess(max(abs(result-ref["boundary_rise_K"])), tail+2e-13)
        self.assertLess(tail, 1e-20)

    def test_sparse_centisecond_clock(self):
        t = np.array([0., .2, .41, .8, 2., 3., 6., 100., 800.])
        audit = compare(t, np.sin(t))
        self.assertLess(audit["series_tail_K"], 1e-11)
        self.assertLess(audit["max_change_K"], 1e-10)
