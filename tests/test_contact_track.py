import unittest

import numpy as np

from os_physics.contact_track import trace


class Track(unittest.TestCase):
    x = np.array([[0., 0.], [1., 0.], [1., 1.], [0., 1.]])
    f = [[0, 1, 2], [0, 2, 3]]

    def test_crossing(self):
        path = [[0., .25], [1., .25]]
        row = trace(self.x, self.f, path, [0., 2.], 1.)
        self.assertEqual([s["face"] for s in row["segments"]], [1, 0])
        # Shape at vertex 3 is max(1/4-t,0), weighted by 2t.
        q = np.array(row["nodal_J"])
        self.assertAlmostEqual(q[3], .25**3/3)
        self.assertAlmostEqual(q.sum(), 1.)
        np.testing.assert_allclose(q @ self.x, [2/3, .25])
        rev = trace(self.x, self.f, path[::-1], [2., 0.], 1.)
        np.testing.assert_allclose(q, rev["nodal_J"])

    def test_shared_edge_and_stationary(self):
        row = trace(self.x, self.f, [[0., 0.], [1., 1.]], [1., 1.], 2.)
        np.testing.assert_allclose(row["nodal_J"], [1., 0., 1., 0.])
        row = trace(self.x, self.f, [[.75, .25]]*2, [1., 3.], 2.)
        np.testing.assert_allclose(row["nodal_J"], [1., 2., 1., 0.])

    def test_missing(self):
        row = trace(self.x, self.f, [[-1., .5], [2., .5]], [1., 1.], 3.)
        self.assertAlmostEqual(row["uncovered_J"], 2.)
        self.assertAlmostEqual(sum(row["nodal_J"]), 1.)
        with self.assertRaises(ValueError):
            trace(self.x, [[0, 1, 0]], [[0., 0.]]*2, [1., 1.], 1.)
