import unittest

import numpy as np

from benchmarks.base_probe_patch_gain import ranges, study


class Gain(unittest.TestCase):
    def test_signed_joint_and_flat(self):
        offsets = np.arange(3.)
        y = np.array([[0., -2.], [1., -2.], [2., -2.]])
        zero = [0., 0.]
        # Second window fixes gain 2. The first then requires t=0.5.
        self.assertEqual(ranges(offsets, y, [1., -4.], [1., 3.], 0., zero, zero, 1),
                         [[.5, .5]])
        self.assertEqual(ranges(offsets, y, [1., -4.], [1., 1.], 0., zero, zero, 1), [])
        self.assertEqual(ranges(offsets, y*0, zero, [1., 1.], 0., zero, zero, 1),
                         [[0., 2.]])

    def test_tail_and_interpolation(self):
        offsets = np.arange(3.)
        y = np.array([[-1., 0.], [0., 0.], [1., 0.]])
        values = (offsets, y, [0., 0.], [1., 1.], .5, [.125, .125], [.125, .125])
        np.testing.assert_allclose(ranges(*values, -1), [[.75, 1.25]])
        np.testing.assert_allclose(ranges(*values, 1), [[.25, 1.75]])
        with self.assertRaises(ValueError):
            study(gain=(0., 1.))

    def test_witness(self):
        result = study(1, 2, 9, 10, tolerance=.01, offset=0.)
        witness, = result["witnesses"]
        self.assertTrue(witness["within"])
        self.assertLessEqual(max(witness["worst_m"]), .01)
