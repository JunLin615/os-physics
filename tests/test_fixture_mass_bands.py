import unittest

import numpy as np
from scipy.sparse import diags, eye

from benchmarks.fixture_mass_bands import check, discrete, primitive, split
from benchmarks.fixture_ramp_laplace import ramp


class ModalDifference(unittest.TestCase):
    def test_discrete_full_solve(self):
        eigen = np.array([.5, 7., 3.])
        probe = np.array([1., -2., .5])
        mass, k = eye(3), diags(eigen)
        gate = (.27, .79)
        for n in (3, 9, 16):
            a, b = (ramp(mass, k, alpha*mass, np.ones(3), probe, 2., n, gate)
                    for alpha in (0., .7))
            self.assertAlmostEqual(probe @ discrete(eigen, .7, 2., n, gate), b-a, places=14)

    def test_critical_damping(self):
        # At omega=1, alpha=2, a unit ramp gives u=t-2+(2+t)exp(-t).
        t = 1.3
        ref = t*t/2-2*t+3-(t+3)*np.exp(-t)
        undamped = t*t/2+np.cos(t)-1
        value, = primitive(np.array([1.]), 2., 2., t)
        self.assertAlmostEqual(value, (ref-undamped)/2, places=14)

    def test_band_boundary(self):
        eigen = (np.array([1., 2., 2., 4.])*2*np.pi)**2
        row, = split(eigen, np.array([1., 2., -2., .5]), .12, 1., (.2, .7), [12], [2., 3.])
        self.assertEqual([r["modes"] for r in row["bands"]], [1, 2, 1])
        self.assertEqual(row["bands"][1]["error_nrad"], 0.)
        self.assertGreater(row["bands"][1]["absolute_error_sum_nrad"], 0.)
        for kw in (dict(cuts=[2., 1.]), dict(cuts=[np.nan]), dict(steps=[])):
            with self.assertRaises(ValueError):
                check(**kw)
