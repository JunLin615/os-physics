import unittest

import numpy as np

from os_physics.stop_bounds import secant, solve


class StopSecant(unittest.TestCase):
    def test_uniform_crossing(self):
        one = np.ones(6)
        closed = solve(.5, one, 2.)["tangent_N_m"]["lower"]
        for start, end in ((-one, 3*one), (3*one, -one)):
            row = secant(.5, start, end, 2., segments=4)
            # The first active quarter has one endpoint at zero.
            np.testing.assert_allclose(row["lower_N_m"], .5*np.array(closed), atol=1.e-15)
            np.testing.assert_allclose(row["upper_N_m"], .75*np.array(closed), atol=1.e-15)
            np.testing.assert_allclose(row["force_change_dot_motion_J"], [8., 12.])

    def test_disk_to_full(self):
        # A hidden compressed disk at the start, constant penetration at the end.
        start = 1.e-6*np.array([-.17, -.57, -.57, -.12, -.07, -.12])
        end = np.full(6, 1.e-8)
        area, stiffness = 5.e-5, 1.e12
        full = np.array(solve(area, end, stiffness)["tangent_N_m"]["lower"])
        # delta = r² µm, integral over the compressed disk in polar coordinates.
        target = (end-start) @ full @ end-np.pi*1.e-10/6
        widths = []
        for n in (2, 8):
            row = secant(area, start, end, stiffness, depth=3, segments=n)
            lo, hi = row["force_change_dot_motion_J"]
            self.assertLess(lo, target)
            self.assertGreater(hi, target)
            widths.append(hi-lo)
        self.assertLess(widths[1], widths[0])
        api = solve(area, start, stiffness, depth=3, end_m=end, segments=8)
        self.assertEqual(row, api["secant"])

    def test_invalid(self):
        zero = np.zeros(6)
        for args in ((zero, zero, 1), (zero, np.ones(3), 1), (zero, zero, 0)):
            with self.assertRaises(ValueError):
                secant(1., args[0], args[1], 1., segments=args[2])
