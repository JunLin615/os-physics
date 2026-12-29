import unittest

import numpy as np

from benchmarks.feedback_bound import allowance, film_bound, geometry
from benchmarks.feedback_coherent import rule, fan_rule
from benchmarks.feedback_phase import reflection


class RayBound(unittest.TestCase):
    def setUp(self):
        self.xyz = np.array([[0.,0.,0.], [1.,0.,0.], [0.,1.,0.]])
        self.edges = np.array([[0,1], [2,0], [2,1]])
        self.layer = dict(n=1.5, thickness_nm=100., dn_dK=.0001, expansion_per_K=.00001)

    def motion(self, field):
        return dict(displacement_m=field(self.xyz), mid_edges=self.edges,
                    mid_displacement_m=field(self.xyz[self.edges].mean(axis=1)))

    def test_linear_phase(self):
        k = 2.
        def field(x):
            return np.column_stack((0*x[:,0], 0*x[:,0], x[:,0]*k*600e-9/(4*np.pi)))
        exact = reflection(1.5, 100, 600)*2*(1+1j*k-np.exp(1j*k))/k**2
        for scheme in rule, fan_rule:
            for order in (6, 10):
                b, m = scheme(order, [1]*3)
                computed = reflection(1.5, 100, 600)*(m @ np.exp(1j*k*b[:,1]))
                budget = allowance(order, 4., 1., None, self.xyz, [0,1,2],
                                   self.motion(field), False, np.zeros(3), self.layer, 600)
                self.assertLess(abs(computed-exact), budget)
                self.assertLess(budget, .01)

    def test_quadratic_height_and_area(self):
        def field(x):
            return np.column_stack((0*x[:,0], 0*x[:,0], .01*(x[:,0]-1/3)**2))
        height, area = geometry(self.xyz, [0,1,2], self.motion(field), 2., True)
        self.assertAlmostEqual(height, .01*(4/3)**2)
        self.assertGreater(area, np.sqrt(1+(.02*2/3)**2))
        with self.assertRaisesRegex(ValueError, "area"):
            geometry(self.xyz, [0,1,2], self.motion(lambda x: -x), 2., True)

    def test_near_null(self):
        with self.assertRaisesRegex(ValueError, "null"):
            film_bound(dict(self.layer, thickness_nm=200), 600, 0., 1.)
        with self.assertRaisesRegex(ValueError, "index"):
            film_bound(dict(self.layer, n=1.), 600, 0., 1.)
