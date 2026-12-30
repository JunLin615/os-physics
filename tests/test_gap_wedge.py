import unittest

import numpy as np
from scipy.sparse import csr_matrix

from benchmarks.replay_gap_coupled import refine


class Wedge(unittest.TestCase):
    def test_shared_plane(self):
        k = csr_matrix([[2., -1.], [-1., 2.]])
        data = refine(k, np.array([4., 0.]), csr_matrix(np.eye(2)), np.array([3., 3.]),
                      1., 4, check=True, profiles=[[-1, 1]])
        # x = 14/9, y = 7/9. Under shifts a-b, a+b, dy=(a-b)/3.
        # The second excess starts at -2/9 with slopes -2/3 and -4/3.
        box = data["check"]["gap_change"]["box"]
        self.assertEqual(box["possible_points"], [1])
        self.assertLessEqual(box["lower_m"], 1/9)
        self.assertGreaterEqual(box["upper_m"], 1/9)
        self.assertLess(box["upper_m"]-box["lower_m"], 1.e-12)

    def test_incomplete_plane(self):
        eye = csr_matrix(np.eye(2))
        with self.assertRaisesRegex(ValueError, "per contact sample"):
            refine(eye, np.ones(2), eye, np.ones(2), 1., 1, check=True, profiles=[[1]])
