import unittest

import numpy as np

from benchmarks.shoe_loaded_history import bound, clip


class History(unittest.TestCase):
    def test_pressure_wedge(self):
        # Shoe moves to the right by t, unit triangle overlap with
        # platen has area (1-t)^2/2, pressure 1+t, offset t.
        yz = np.array([[0., 0.], [1., 0.], [0., 1.]])
        p = np.column_stack((np.zeros(3), yz))
        a = p+[1., 0., 0.]
        shoe = np.array([a, a+[1., 1., 0.]])
        plate = np.array([p, p])
        expected = [1/48, 13/384]
        old = 1.
        for panels in (4, 16, 64):
            r = bound(shoe, plate, yz, [[0, 1, 2]], 1., 1., .5, panels)
            lo, hi = r.T
            self.assertTrue(np.all(lo <= expected))
            self.assertTrue(np.all(hi >= expected))
            self.assertLess(hi[1]-lo[1], old)
            old = hi[1]-lo[1]
        self.assertLess(old, .01)

    def test_clipped_moments(self):
        # Triangle with both y and z at least 1/4.
        v = clip([[-.25, .75, -.25], [-.25, -.25, .75]])
        np.testing.assert_allclose(v, [1/24, 5/48, 5/48])
