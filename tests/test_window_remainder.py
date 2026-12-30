import unittest

import numpy as np
from mpmath import mp

from benchmarks.window_local import study
from os_physics.modal_design import _drift_remainder


class Remainder(unittest.TestCase):
    def test_short_mixed_clocks(self):
        for bits in (20, 53):
            result = study(.0001, bits)
            self.assertLess(max(map(abs, result["relative_error"].values())), 1.e-9)

    def test_short_and_narrow(self):
        ctx = mp.clone()
        ctx.dps = 80
        windows = [[0., 1.e-8], [.12499999999999999, .125]]
        for damping in (0., .02, 1.-2.**-53):
            gen = ctx.matrix([[0, 1], [-1, -2*damping]])
            reference = []
            for a, b in windows:
                a, b = ctx.mpf(a), ctx.mpf(b)
                mean = gen**-1*(ctx.expm(gen*b)-ctx.expm(gen*a))/(b-a)
                reference.append([float(mean[0, 0]-1), float(mean[0, 1]-(a+b)/2)])
            result = _drift_remainder(np.array([.5/np.pi]), windows, damping)
            np.testing.assert_allclose(result[:, 0], reference, rtol=1.e-14, atol=0.)
