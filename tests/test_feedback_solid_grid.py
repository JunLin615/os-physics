import unittest

import numpy as np

from benchmarks.feedback_solid import L, prism
from benchmarks.feedback_solid_grid import front_seed, compare


class PrismGrid(unittest.TestCase):
    def test_front_transfer(self):
        old, new = prism(2, 1), prism(3, 3)
        x = np.array(old["structure"]["nodes_m"])
        initial = 300.+(x[:, 0]+2*x[:, 1])/L
        seed = front_seed(old, new, initial)
        front = new["observe"]
        y = np.array(new["structure"]["nodes_m"])[front]
        np.testing.assert_allclose(seed[front], 300.+(y[:, 0]+2*y[:, 1])/L)
        new["structure"]["nodes_m"][front[0]][0] = -L
        with self.assertRaisesRegex(ValueError, "uncovered"):
            front_seed(old, new, initial)

    def test_seed_rows(self):
        rows = list(compare(n=2, depth=1, order=2, watts=.2, seeds=[300.5, 361.],
                            fine=3, deep=2, high=3))
        self.assertEqual(len(rows), 10)
        for row in rows[1::2]:
            self.assertIn("unresolved", row)
        self.assertEqual(rows[0]["delta_K"], 0.)
        self.assertGreater(rows[4]["delta_K"], .01)
        self.assertLess(abs(rows[8]["delta_K"]), .001)
