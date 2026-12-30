from fractions import Fraction as Q
import unittest

import numpy as np

from benchmarks.fin_clock_assembly import _drive, assemble


class ClockAssembly(unittest.TestCase):
    def test_offsets_and_projected_drive(self):
        z = np.array([2+1j, 4+1j, 3+7j, 3+11j])
        span = np.array([1., 1., 0., 0.])
        delta = [Q(t) for t in (2, 8, -5, -21)]
        radius = _drive(z, span, delta, [Q()]*4, 0.)
        self.assertGreaterEqual(radius, 5)
        self.assertAlmostEqual(radius, 5)
        shifted = [d+offset for d, offset in zip(delta, (700, 700, -90, -90))]
        self.assertEqual(radius, _drive(z, span, shifted, [Q()]*4, 0.))
        with self.assertRaises(ArithmeticError):
            _drive(z, span, delta, [Q(1)]*4, 0.)
        with self.assertRaises(ArithmeticError):
            _drive(z*0, span, delta, [Q()]*4, 0.)

    def test_tiny_product_defect(self):
        z = np.array([2+.25j, 4+.25j, 3+7j, 3+11j])
        span = np.array([1., 1., 0., 0.])
        readings = z.real*1e-6
        shifts = np.full((4, 8), .001+.002j)
        rows = np.zeros((4, 19))
        rows[:, 11:] = (z[:, None]*shifts).real
        clean, _ = assemble(rows, z, span, readings, 0., np.zeros(4), np.zeros(4),
                            shifts, np.zeros(4))
        rows[2, 13] += 1e-3
        a, b = assemble(rows, z, span, readings, 0., np.zeros(4), np.zeros(4),
                        shifts, np.zeros(4))
        for i, v in enumerate(z):
            d = Q(readings[i])*10**6-Q(v.real)
            diff = max(abs(Q(v.real)*Q(s.real)-Q(v.imag)*Q(s.imag)-Q(w))
                       for s, w in zip(shifts[i], rows[i, 11:]))
            self.assertGreaterEqual(Q(a[i]), d+diff)
            self.assertGreaterEqual(Q(b[i]), -d+diff)
        self.assertGreater(a[2], .00099)
        self.assertAlmostEqual(a[2]-clean[2], .001)
        self.assertEqual(a[0], clean[0])

    def test_complete_signed_fit(self):
        from benchmarks.fin_clock_domain import relax
        from benchmarks.fin_clock_material import compare

        class Probe:
            windows = np.zeros((2, 3))

            def __init__(self, scale):
                self.values = scale*np.array([-1., 0., 1.])

            def evaluate(self, *args, **kwargs):
                return self.values, np.zeros((3, 3)), np.zeros(3), np.zeros(3)

        filters = [[Probe(1.), Probe(1j)]]*2
        # A middle-only outlier cannot be absorbed by the affine fit.
        data = [np.array([0., 1., 0., 0., 0., 0.])/2**18]*2
        exact = 10**6/2**19
        point = np.zeros(3)
        for hulls in (None, [(np.zeros((2, 8)), np.zeros(2))]*2):
            audit = {}
            bound, _ = relax(filters, data, point, point, 1., hulls=hulls,
                             check_assembly=True, audit=audit)
            self.assertLessEqual(bound, exact)
            self.assertGreaterEqual(audit["upper_uK"], exact)
            self.assertAlmostEqual(bound, exact)
        with self.assertRaises(ValueError):
            compare(check_assembly=True)
