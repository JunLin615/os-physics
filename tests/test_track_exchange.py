import unittest

import numpy as np

from os_physics.contact_track import exchange


class Exchange(unittest.TestCase):
    x = np.array([[0., 0.], [1., 0.], [1., 1.], [0., 1.]])
    f = [[0, 1, 2], [0, 2, 3]]

    def test_analytic(self):
        # Platen rise x*t at x=t, h=t. The x moment integrates t^4.
        a, b, lost = exchange(self.x, self.f, [[0., .25], [1., .25]], [0., 1.], 1.)
        self.assertEqual(lost, 0.)
        for matrix in (a, b):
            np.testing.assert_allclose(matrix @ np.ones(5), 0., atol=1e-15)
            self.assertGreater(np.linalg.eigvalsh(matrix.toarray()).min(), -1e-15)
        q = b @ np.r_[0., self.x[:, 0]]
        self.assertAlmostEqual(q.sum(), 0.)
        self.assertAlmostEqual(q[0], -.25)
        self.assertAlmostEqual(q[1:] @ self.x[:, 0], .2)

    def test_outside(self):
        a, b, lost = exchange(self.x, self.f, [[-2., .25], [-1., .25]], [2., 4.], 2.)
        self.assertAlmostEqual(lost, 6.)
        self.assertEqual(a.nnz+b.nnz, 0)
        with self.assertRaises(ValueError):
            exchange(self.x, self.f, [[0., .25]]*2, [-1., 2.], 1.)

    def test_storage(self):
        a, b, lost = exchange(self.x, self.f, [[0., .25], [1., .25]], [1., 1.], .5)
        old = np.r_[1., np.zeros(4)]
        cap = np.diag([1., 2., 3., 4., 5.])
        new = np.linalg.solve(cap+b.toarray(), cap @ old-a @ old)
        self.assertAlmostEqual(np.sum(cap @ (new-old)), 0.)
        self.assertLess(new[0], old[0])
        self.assertGreater(new[1:].min(), 0.)
