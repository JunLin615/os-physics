import unittest

import numpy as np

from benchmarks.fixture_impulse_heat import heat
from benchmarks.fixture_transfer import SIZE, mesh


class Moments(unittest.TestCase):
    x, y = np.meshgrid(np.linspace(0, 1, 3), np.linspace(0, 1, 5), indexing="ij")
    scale = .4*1.e3*SIZE[0]*SIZE[1]/10
    counts = (20, 4, 1)
    xyz = np.asarray(mesh(counts, SIZE, "bench")["nodes_m"])

    def test_cancelled_heat(self):
        theta = self.xyz[:, 1]/SIZE[1]-.5
        one = np.ones_like(self.x)
        row = heat(one, one, 0.*one, theta, theta, self.counts, 1., 0, moments=True)
        self.assertAlmostEqual(row["lower_J"], 0.)
        self.assertAlmostEqual(row["upper_J"], 0.)
        moments = np.array(row["moment_Jm"])/self.scale
        np.testing.assert_allclose(moments[0], 0., atol=1.e-15)
        np.testing.assert_allclose(moments[1], SIZE[1]/12)

    def test_nonuniform_heat(self):
        theta = (self.xyz[:, 0]-.018)/.002
        p = self.x**2+self.y
        row = heat(p, p, 0.*p, theta, theta, self.counts, 1., 1, moments=True)
        x, y = np.array(row["moment_Jm"])/self.scale
        np.testing.assert_allclose(x, .002*(1/5+1/6))
        np.testing.assert_allclose(y, .008*(1/8+1/6))
