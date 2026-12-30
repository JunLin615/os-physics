from itertools import combinations
from math import factorial
import unittest

import numpy as np

from benchmarks.fixture_feedback import study, _reflected_path
from benchmarks.fixture_flux import _tetra
from benchmarks.fixture_local import stress_path
from benchmarks.fixture_transfer import GAP, SIZE, SLOPE, _mechanical
from benchmarks.fixture_trilinear import element


class Trilinear(unittest.TestCase):
    def test_virtual_work(self):
        # Unit simplex, theta = xyz. Integral of (xyz)^k = k!^3/(3k+3)!.
        points = np.vstack([np.zeros(3), np.eye(3)])
        grad = np.vstack([-np.ones(3), np.eye(3)])
        material = dict(alpha_per_K=2., alpha_law=dict(slope_per_K2=6.),
                        stiffness_law=dict(slope_per_K=.5))
        temp = np.zeros(8)
        temp[-1] = 1.
        K, f = element(grad, 1/6, np.eye(6), material, points, temp)
        mid = np.array([(a+b)/2 for a, b in combinations(points, 2)])
        u = (np.vstack([points, mid])*[1., 0., 0.]).ravel()
        m = [factorial(k)**3/factorial(3*k+3) for k in range(4)]
        self.assertAlmostEqual(u @ K @ u, m[0]+.5*m[1], places=14)
        self.assertAlmostEqual(u @ f, 2*m[1]+4*m[2]+1.5*m[3], places=14)

    def test_oblique(self):
        counts = (1, 1, 1)
        xyz = _tetra(counts, 3)[0]
        temp = (xyz/SIZE).prod(axis=1)
        edges = np.array(list(combinations(range(8), 2)))
        motion = dict(trilinear=True, displacement_m=np.zeros_like(xyz),
                      mid_edges=edges, mid_displacement_m=np.zeros((len(edges),3)))
        line = np.array([[0., 0., 0.], [.8, .6, .4]])*SIZE
        # With no displacement, theta = c*t^3 along the line.
        c = .8*.6*.4
        scale = -5*28e9*2e-5
        mean = scale*(c/4+SLOPE*c*c/7)
        second = scale**2*(c*c/7+2*SLOPE*c**3/10+SLOPE**2*c**4/13)
        for row in (stress_path(line, "P1", counts, temp, motion),
                    _reflected_path(line, counts, temp, motion)):
            self.assertAlmostEqual(row["mean_stress_Pa"][2][2], mean)
            self.assertAlmostEqual(row["std_stress_Pa"][2][2], np.sqrt(second-mean**2))

    def test_affine(self):
        xyz = _tetra((10, 2, 1), 3)[0]
        settings = dict(plane=1, layers=1, gap_nm=GAP)
        for reverse in (False, True):
            a, b = [_mechanical("P1", xyz @ [1., 4., 25.], settings, 2,
                                reverse_z=reverse, trilinear=t) for t in (True, False)]
            self.assertAlmostEqual(a, b, places=6)
        with self.assertRaises(ValueError):
            study(trilinear=True)
        row = study("P1", trilinear=True, reverse_z=True)
        self.assertEqual(row["mechanical_temperature"], "Q1")
        self.assertLess(abs(row["history"][-1]["balance_W"]), 1e-10)
        self.assertIn("mean_stress_Pa", row["path"])

    def test_increment_virtual_work(self):
        # On a unit simplex change theta from xyz to (1+h)xyz.
        # Use exact rational moments even for h of one ulp.
        from fractions import Fraction as F

        points = np.vstack([np.zeros(3), np.eye(3)])
        grad = np.vstack([-np.ones(3), np.eye(3)])
        material = dict(alpha_per_K=2., alpha_law=dict(slope_per_K2=6.),
                        stiffness_law=dict(slope_per_K=.5))
        mid = np.array([(a+b)/2 for a, b in combinations(points, 2)])
        u = (np.vstack([points, mid])*[1., 0., 0.]).ravel()
        temp = np.zeros(8)
        temp[-1] = 1.
        for h in (F(1, 2**52), F(-1, 4)):
            change = [((1+h)**k-1)*F(factorial(k)**3, factorial(3*k+3)) for k in range(4)]
            K, f = element(grad, 1/6, np.eye(6), material, points,
                           temp*float(1+h), reference=temp)
            elastic = float(change[1]/2)
            thermal = float(2*change[1]+4*change[2]+3*change[3]/2)
            np.testing.assert_allclose([u @ K @ u, u @ f], [elastic, thermal], rtol=5.e-14, atol=0.)

    def test_increment_range(self):
        from benchmarks.fixture_trilinear import assemble

        law = dict(range_delta_K=[0., 1.])
        body = dict(materials=[dict(alpha_law=law, stiffness_law=law)])
        with self.assertRaisesRegex(ValueError, "outside"):
            assemble(body, np.ones(8), (1, 1, 1), reference=-np.ones(8))

    def test_direction_virtual_work(self):
        # Differentiate at theta=xyz in the spatially constant direction -2.
        points = np.vstack([np.zeros(3), np.eye(3)])
        grad = np.vstack([-np.ones(3), np.eye(3)])
        material = dict(alpha_per_K=2., alpha_law=dict(slope_per_K2=6.),
                        stiffness_law=dict(slope_per_K=.5))
        mid = np.array([(a+b)/2 for a, b in combinations(points, 2)])
        u = (np.vstack([points, mid])*[1., 0., 0.]).ravel()
        temp = np.zeros(8)
        temp[-1] = 1.
        K, f = element(grad, 1/6, np.eye(6), material, points, temp, direction=-2*np.ones(8))
        m = [factorial(k)**3/factorial(3*k+3) for k in range(3)]
        self.assertAlmostEqual(u @ K @ u, -m[0], places=14)
        self.assertAlmostEqual(u @ f, -4*m[0]-16*m[1]-9*m[2], places=14)
        with self.assertRaises(ValueError):
            element(grad, 1/6, np.eye(6), material, points, temp, reference=temp, direction=temp)

    def test_ramp_derivative(self):
        from benchmarks.fixture_initial_ramp import temperatures
        from benchmarks.fixture_ramp_direction import check, direction

        counts = (3, 2, 1)
        run = dict(thermal=counts, thermal_delta_K=np.full(24, .25))
        a, b = [temperatures(run, amplitude, 4) for amplitude in (-.25, .25)]
        for i in range(5):
            np.testing.assert_allclose(2*(b[i]-a[i]), direction(counts, i/4), atol=2.e-16)
        with self.assertRaises(ValueError):
            check(checks=[0.])
