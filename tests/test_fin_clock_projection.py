from fractions import Fraction as Q
from itertools import product
import unittest

import numpy as np

from benchmarks.fin_clock_assembly import _projection, _update_columns, assemble
from benchmarks.fin_clock_domain import relax
from benchmarks.fin_clock_enclosure import exclude


class DriveProjection(unittest.TestCase):
    def test_exact_fit_and_independent_zeros(self):
        z = np.array([2+1j, 4+1j, 3+7j, 3+11j])
        span = np.array([1., 1., 0., 0.])
        delta = [Q(t) for t in (702, 708, -95, -111)]
        radius, centre, residual = _projection(z, span, delta, [Q()]*4, 0.)
        self.assertEqual(centre, (4, 4))
        self.assertEqual(residual, 0)
        self.assertGreaterEqual(radius, 5)
        with self.assertRaises(ValueError):
            relax([], [], None, None, 0., project_drive=True)
        with self.assertRaises(ValueError):
            exclude(project_drive=1)

    def test_column_rounding(self):
        row = np.zeros(19)
        jac = [1j, 3., -2j]
        widths = [2, 3, 4]
        drive = (Q(1, 3), Q(2, 3))
        loss = _update_columns(row, drive, jac, widths, 1j, [3j, 1., -1j, 6.]*2)
        expected = [Q(-2, 3), Q(1), Q(4, 3)]
        corners = [-1, Q(-2, 3), Q(1, 3), -4]*2
        for signs, j in product(product((-1, 1), repeat=3), range(8)):
            error = sum((Q(x)-y)*s*h for x, y, s, h in
                        zip(row[8:11], expected, signs, widths, strict=True))
            self.assertLessEqual(abs(error+Q(row[11+j])-corners[j]), loss)
        self.assertGreater(loss, 0)

    def test_signed_rows_for_true_product(self):
        # All factors in the synthetic observations are exactly dyadic.
        z = np.array([-3., 0., 3., -2j, 0j, 2j])*10**6
        span = np.repeat([1., 0.], 3)
        jac = z[:, None]*np.array([.5j, .25, -.25j])
        half = np.array([1., 2., 4.])/1024
        change = abs(z)*2/1024
        shifts = np.tile(np.array([.5j, -.5]*4)/1024, (6, 1))
        weights = np.array([.25, .75]+[0.]*6)
        drive = 1.5-.25j
        offset = 10**6*(span-.5)
        for signs in product((-1, 1), repeat=3):
            point = half*signs
            true = (z+jac@point)*(1+shifts@weights)
            readings = ((drive*true).real+offset)/10**6
            audit = {}
            rows = np.zeros((6, 19))
            a, b = assemble(rows, z, span, readings, 0., change, np.zeros(6),
                            shifts, np.zeros(6), projection=(jac, half, audit))
            bounds = audit["drive_bounds"][0]
            self.assertLess(bounds["projected_cross_uK"], bounds["unit_cross_uK"]/10)
            for i, row in enumerate(rows):
                value = (Q(((drive-1)*z[i]).real)+Q(offset[i])+
                         sum(Q(x)*Q(y) for x, y in zip(row[8:], [*point, *weights], strict=True)))
                self.assertLessEqual(value, Q(a[i]))
                self.assertLessEqual(-value, Q(b[i]))

    def test_zero_residual_joint_fit(self):
        class Probe:
            windows = np.zeros((2, 3))

            def __init__(self, z):
                self.z = z

            def evaluate(self, *args, **kwargs):
                return self.z, np.zeros((3, 3)), np.zeros(3), np.zeros(3)

        z = np.array([-1., 0., 1.])*10**6
        filters = [[Probe(z), Probe(1j*z)]]*2
        readings = [np.array([-1., .5, 2., .5, 0., -.5])]*2
        audit = {}
        point = np.zeros(3)
        lower, _ = relax(filters, readings, point, point, 0., audit=audit,
                         check_assembly=True, project_drive=True)
        self.assertEqual(lower, 0.)
        self.assertEqual(audit["upper_uK"], 0.)
        self.assertEqual(len(audit["drive_bounds"]), 2)
        for run in audit["drive_bounds"]:
            self.assertEqual(run["projected_radius"], 0.)
            self.assertAlmostEqual(run["unit_radius"], 2**-.5)
