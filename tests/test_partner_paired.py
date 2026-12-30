import unittest

import numpy as np

from benchmarks.shoe_partner_paired import difference


class ReentryContrast(unittest.TestCase):
    def test_only_exit_and_return(self):
        yz = np.array([[0., 0.], [1., 0.], [0., 1.], [1., 1.]])
        f = [[0, 1, 3], [0, 3, 2]]
        plate = np.column_stack([np.zeros(4), yz])
        x = np.array([plate, plate+[0., .2, 0.], plate])

        def compare(y, states):
            return difference(yz, f, states, np.array([[1., y, .5]]*len(states)),
                              [y, .5], 1., 10., .2, 1)

        self.assertIsNone(compare(.3, x))
        self.assertIsNone(compare(.1, x[:2]))
        self.assertIsNone(compare(.1, x[1:]))
        value, radius = compare(.1, x)
        self.assertAlmostEqual(value, .004)
        self.assertLess(radius, 1e-14)
        # The stress vanishes on the face before exit.
        opened = np.array([plate, plate+[2., 0., 0.], plate+[2., .2, 0.], plate])
        self.assertIsNone(compare(.1, opened))
