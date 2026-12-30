from fractions import Fraction as Q
import unittest

import numpy as np
from numpy.polynomial.legendre import leggauss, legval

from benchmarks.base_probe_fan import fan
from benchmarks.base_probe_fan_relax import moments, quadrature, relax


class FanProjection(unittest.TestCase):
    def test_rules_cover_required_degree(self):
        for n in (6, 9, 12):
            nodes = list(quadrature(n))
            for i in range(n+1):
                self.assertEqual(sum(w*t**i for t, w in nodes), Q(1, i+1))

    def test_unit_resultant_and_bending(self):
        for j, axis in enumerate("yz", start=1):
            _, rays, weights = fan(2, component=axis)
            field = moments(rays, weights, 1)
            self.assertEqual(field[0][0][0, 0, 0, 0], 0)
            self.assertEqual(field[0][j][0, 0, 0, 0], 100)
            # Stress_xx times the transverse coordinate integrates to
            # -length²/2 for unit transverse tip force.
            key = (0, int(j == 1), int(j == 2), 0)
            self.assertEqual(field[0][0][key]/(500*20*3), -Q(1, 50))

    def test_prism_cross_moment_against_tensor_gauss(self):
        # A single inclined ray, no resultant repair. The local rule
        # integrates independent coordinates on the unit reference prism.
        ray = (Q(2, 7), -Q(1, 10))
        field = moments([ray], [Q(1)], 2)
        points, weights = leggauss(6)
        t, y, z = np.meshgrid(*([points]*3), indexing="ij")
        a, b = map(float, ray)
        coords = [-t, .6+.2*y-2*a*(t+1), .2+.2*z-2*b*(t+1)]
        for index in ((3, 4, 2), (1, 5, 3), (5, 2, 2)):
            values = np.ones_like(t)
            for x, n in zip(coords, index):
                values *= (2*n+1)*legval(x, [0.]*n+[1.])
            mean = np.einsum("i,j,k,ijk", weights, weights, weights, values)/8
            self.assertAlmostEqual(float(field[1][2][index+(0,)]), 100*a*b*mean, places=9)

    def test_nested_self_equilibrated_spaces(self):
        start, first = relax(2, 1, "z")
        _, second = relax(2, 2, "z")
        self.assertGreater(start, first)
        self.assertGreater(first, second)
        self.assertGreater(second, 0)
