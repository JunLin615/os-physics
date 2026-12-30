import unittest

import numpy as np

from benchmarks.shoe_partner_motion import audit, crossing, stroke
from benchmarks.shoe_strip_ramp import _point


class MovingWork(unittest.TestCase):
    def test_flat_crossing(self):
        yz = np.array([[0., 0.], [1., 0.], [0., 1.], [1., 1.]])
        faces = [[0, 1, 3], [0, 3, 2]]
        plate = np.column_stack([np.zeros(4), yz])
        q = [1., .6, .5]
        times, p, t = stroke(yz, faces, [plate, plate+[0., .3, 0.]], [q, q], q[1:], 1., 1., 1)
        self.assertAlmostEqual(times[2], 1/3)
        energy, shear, _ = _point(p, t, .2, 1.)
        self.assertAlmostEqual(energy.sum(), .2*(.3-.2))
        np.testing.assert_allclose(shear, [.2, 0.], atol=1e-15)

    def test_opening_and_exit(self):
        yz = np.array([[0., 0.], [1., 0.], [0., 1.]])
        plate = np.column_stack([np.zeros(3), yz])
        q = [[.2, .75, .2], [.2, .15, .2]]
        for axis in (0, 2):
            b = plate.copy()
            b[1, axis] = 1.
            args = yz, [[0, 1, 2]], [plate, b], q, q[0][1:], 1., 1., 1
            if axis:
                with self.assertRaises(ValueError):
                    stroke(*args)
            else:
                _, p, _ = stroke(*args)
                self.assertEqual(np.count_nonzero(p == 0.), 2)
                self.assertLess(p.min(), 0.)

    def test_contact_refinement_does_not_repair_sparse_shear(self):
        a = audit(crossing(), 2)
        self.assertLess(a["margin_N"], -.4)
        self.assertTrue(all(-4e-9 < v < -3e-9 for v in a["change_J"]))
