import math
import unittest

import numpy as np

from benchmarks.release_rejoin import history


class Rejoin(unittest.TestCase):
    def setUp(self):
        self.a = (9., 1e6, .0001, 3e-5, "insulated")
        self.b = (1., 1e6, .0001, 1e-5, "insulated")
        self.start = (.001, 0., 1., 1., (250., 0.))
        self.end = (.001, 0., 0., 0., (0., 0.))

    def test_storage(self):
        steps = [self.start, (.001, 0., .5, 0., None), self.end]
        rows = history(self.a, self.b, 0., 12, steps)
        before, gap, after = [row["integral_J_m2"] for row in rows]
        np.testing.assert_allclose(gap, before, rtol=0., atol=1e-13)
        self.assertGreater(after[0].real, before[0].real)
        self.assertAlmostEqual(after.sum().real, .125, delta=1e-13)

    def test_source_phase(self):
        def final(steps):
            return history(self.a, self.b, math.tau/.001, 12, steps)[-1]["surface_K"]
        half = (.0005, 0., 1., 1., (250., 125.))
        other = (.0005, 0., 1., 1., (-125., 0.))
        np.testing.assert_allclose(final([half, other]), final([self.start]), rtol=0., atol=1e-14)

    def test_registration(self):
        def origin(speed):
            steps = [self.start, (.001, 0., speed, 0., None), self.end]
            dc, ac = [history(self.a, self.b, q, 16, steps)[-1]["surface_K"]
                      for q in (0., math.tau/.001)]
            return (dc+ac).real
        fixed, half, full = map(origin, (0., .5, 1.))
        self.assertLess(fixed[0], fixed[1])
        self.assertGreater(half[0], half[1])
        np.testing.assert_allclose(full, fixed, rtol=0., atol=1e-14)
