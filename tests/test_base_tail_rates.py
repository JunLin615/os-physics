import unittest

import numpy as np

from benchmarks.base_gate_rate import gate_ends, reference_gates
from benchmarks.base_shutter import average


class TailRates(unittest.TestCase):
    def test_representative_and_residual(self):
        widths = np.array([.003, .009])
        for low in (-2000, -1000, 0, 1000):
            high = low+1000
            mid = (low+high)/2
            ref, shift, eps, extra = reference_gates(widths, 2000, (low, high))
            for i, t in enumerate((.0065, .0145)):
                pair = gate_ends(i, t, widths[i], [0., mid, -mid])
                np.testing.assert_allclose(pair, t+shift[i]+np.array([-.5, .5])*ref[i])
                _, signal = average(np.array([0., .03]), lambda s: s**2/2,
                                    ref[i], shift_s=shift[i])
                self.assertAlmostEqual(signal(t), np.mean(pair))
                for y in (low, mid, high):
                    for x in (-2000, 0, 2000):
                        z = -x/2-y
                        if abs(z) > 2000:
                            continue
                        actual = gate_ends(i, t, widths[i], [x, y, z])
                        step = widths[i]*(y-mid)*1e-6
                        self.assertLessEqual(abs(step), ref[i]*eps[i]+1e-17)
                        residual = actual-pair-np.array([-.5, .5])*step
                        self.assertLessEqual(abs(residual[i]), extra[i]+1e-17)
                        self.assertLess(abs(residual[1-i]), 1e-17)
