import unittest

import numpy as np
from scipy.linalg import eigh

from benchmarks.base_probe_arrival import ACC, TAU, TICKS
from benchmarks.base_probe_arrival_line import GATES_US, bound, study
from benchmarks.base_probe_arrival_patch import average
from benchmarks.base_probe_arrival_plane import acceleration, line
from benchmarks.base_probe_wave import Pulse, filtered


class Line(unittest.TestCase):
    def test_plane_strain_causal_guard(self):
        first, limit, ceiling = bound(1e-5, .002)
        self.assertLess(.0046734, first)
        self.assertLess(first, .0046735)
        self.assertGreater(limit, .00469)
        self.assertEqual(ceiling[0], 0.)
        self.assertGreater(ceiling[1], 0.)
        self.assertLess(ceiling[1], ceiling[2])
        for args in ((0., .002), (.0001, .00001), (.00001, .004)):
            with self.assertRaises(ValueError):
                bound(*args)

    def test_direct_plane_eigenmodes(self):
        cells, order = 2, 3
        _, mz, matrix, _ = acceleration(cells, order)
        mx = line(.2, 2*cells, order)[1][1:]
        mass = np.tile(np.kron(mx, mz), 2)
        square, modes = eigh(-mass[:, None]*matrix.toarray(), np.diag(mass))
        load = -mass[:len(mass)//2] @ modes[:len(mass)//2]
        tip = modes[:len(mass)//2][-len(mz):]
        report = study(cells, order)
        for name, width in (("broad_m", .002), ("narrow_m", .00001)):
            row = average(cells, order, .056, .00001)-average(cells, order, .05, width)
            modal = (row @ tip)*load
            expected = []
            for a, b in GATES_US:
                pulse = Pulse(tuple(t/10 for t in TICKS), ACC[0], (a/1000, b/1000), TAU, 0.)
                expected.append(filtered(np.sqrt(square), modal, pulse)[0])
            np.testing.assert_allclose(report[name], expected, atol=2e-17)
