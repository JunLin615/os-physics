from math import factorial
import unittest

import numpy as np

from benchmarks.shoe_strip_exchange import compare
from os_physics.contact_heat import interval, operator


class Interval(unittest.TestCase):
    x = [[0., 0., 0.], [1., 0., 0.], [0., 1., 0.]]
    f = [[0, 1, 2]]

    def test_moving_line(self):
        # p=x-t over the unit right triangle. Time moments are x²/2 and x³/6.
        a, b = interval(self.x, self.f, [0, 1, 0], [-1, 0, -1], 1., order=4)
        for matrix, degree, factor in ((a+b, 2, 2), (b, 3, 6)):
            for i in range(3):
                for j in range(3):
                    n = degree+(i == 1)+(j == 1)
                    m = 2+degree-n
                    # Integrate the remaining barycentric monomial.
                    value = factorial(n)*factorial(m if i == j else 0)/factorial(4+degree)
                    self.assertAlmostEqual(matrix[i, j], value/factor, delta=1e-15)

    def test_brief_contact_and_background(self):
        p = np.ones(3)
        a, b = interval(self.x, self.f, p, -99*p, 3., .2, order=2)
        base = operator(self.x, self.f, p, 1.).toarray()
        np.testing.assert_allclose((a+b).toarray(), (.2+3*.005)*base)
        np.testing.assert_allclose(b.toarray(), (.1+3*.01**2/6)*base)

    def test_reversed_mixed_front(self):
        p, q = [1., -3., 0.], [-1., 2., 1.]
        a, b = interval(self.x, self.f, p, q, 1.)
        c, d = interval(self.x, self.f, q, p, 1.)
        np.testing.assert_allclose(a.toarray(), d.toarray())
        np.testing.assert_allclose(b.toarray(), c.toarray())
        for end, order in ((p, 0), (p, True), ([np.nan]*3, 2), (p[:2], 1)):
            with self.assertRaises(ValueError):
                interval(self.x, self.f, p, end, 1., order=order)

    def test_opening(self):
        row = compare()
        self.assertGreater(row["withdrawal_bath_J"], 0.)
        self.assertEqual(row["open_bath_J"], 0.)
        self.assertTrue(row["pair_exceeded"])
        self.assertLess(row["peak_defect_J"], 1e-14)
