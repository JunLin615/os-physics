import unittest

import numpy as np

from benchmarks.fin_clock_polish import refine


class LinearFilter:
    def evaluate(self, point, half):
        jac = np.vstack((np.zeros((3, 3)), np.eye(3)))
        return np.array([0., 1., 1j, 0., 0., 0.])+jac@point, jac


class JointFit(unittest.TestCase):
    def setUp(self):
        self.filters = [[LinearFilter()]*2]*2
        point = [.11443, .25, .001]
        z, _ = LinearFilter().evaluate(point, None)
        self.answer = [1., .2, 1., -2., 1., -.1, 0., 3., *point]
        self.targets = [[(d*z).real+offset for offset in pair]
                        for d, pair in ((1.+.2j, (1., -2.)), (1.-.1j, (0., 3.)))]
        self.start = [1., 0., 0., 0.]*2+[.12, 0., 0.]

    def test_shared_clock_and_independent_phase(self):
        best, costs = refine(self.filters, self.targets, self.start)
        np.testing.assert_allclose(best, self.answer, atol=1e-10)
        self.assertLess(min(costs), 1e-10)
        self.assertGreater(costs[0], 1.)

    def test_shared_drive_cannot_explain_channel_specific_slope(self):
        self.targets[0][1][1] += .5
        _, costs = refine(self.filters, self.targets, self.start)
        # First-channel slope k <= 1+2R. Second-channel difference
        # between samples 1 and 3 requires 1.5-.11443 <= .9k+2R
        # because delay >= .1. Thus even the ideal .125 is impossible.
        lower = .48557/3.8
        self.assertGreaterEqual(min(costs), lower-1e-12)
        self.assertLess(min(costs)-lower, 2e-6)
        # In a separate fixed-response control there is no bilinear
        # clock remainder. Sample 4 at .25 gives 1.25 <= .75k+2R,
        # so R >= 1/7. Here the lower bound is attained.
        class FixedFilter(LinearFilter):
            def evaluate(self, point, half):
                values, jac = super().evaluate([.11443, .25, .001], half)
                return values, np.zeros_like(jac)

        _, fixed = refine([[FixedFilter()]*2]*2, self.targets, self.start)
        self.assertAlmostEqual(min(fixed), 1/7)

    def test_invalid_controls(self):
        for point in (self.start[:-1], self.start[:-3]+[.12, -1, 0.]):
            with self.assertRaises(ValueError):
                refine(self.filters, self.targets, point)
        self.targets[0][0] = [1]
        with self.assertRaises(ValueError):
            refine(self.filters, self.targets, self.start)
