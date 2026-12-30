from math import sqrt
import unittest

import numpy as np

from benchmarks.base_probe_arrival_corner import CORNER, GATES
from benchmarks.base_probe_arrival_plane import _solve, acceleration, line, loads
from benchmarks.base_probe_arrival_side import projection, study, tensor


class Side(unittest.TestCase):
    def test_partial_ramp_moments(self):
        t, speed = .00037, sqrt(1920)
        for order in (1, 4, 7):
            x, mass, *_ = line(.2, 6, order)
            fx, fz = projection(3, order, np.array([t]), .01)
            np.testing.assert_array_equal(fx, 0.)
            for k in range(1, order+1):
                expected = (640*3250/.01*speed**k*t**(k+3)/((k+1)*(k+2)*(k+3)))
                self.assertAlmostEqual((fz[0] @ (mass[1:]*x[1:]**k))/expected, 1., places=11)

    def test_separated_operator_against_blocks(self):
        _, _, matrix, upper = acceleration(3, 4)
        _, _, apply, bound = tensor(3, 4)
        self.assertEqual(bound, upper)
        sample = np.random.default_rng(241).normal(size=matrix.shape[0])
        np.testing.assert_allclose(matrix @ sample, apply @ sample, rtol=1e-11, atol=1e-6)

    def test_causal_difference_against_forced_replay(self):
        report = study(3, 2, 10, nodal=True)

        def shifted(cells, order, times, top_mass):
            x, *_ = line(.2, 2*cells, order)
            return sum(c*loads(x[1:], np.maximum(0., times-i*40e-6), top_mass, axial_only=True)
                       for i, c in enumerate((0, -3, 3, -1)))

        control, _ = _solve(3, 2, 10, False, GATES, CORNER, z_plane=True, project=shifted)
        np.testing.assert_allclose(control, report["causal_difference_m"][0], atol=1e-20, rtol=1e-9)
