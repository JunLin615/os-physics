import unittest

import numpy as np

from os_physics.contact_replay import remesh


class Chart(unittest.TestCase):
    def test_vertex_order(self):
        x = np.array([[0., 0.], [1., 0.], [1., 1.], [0., 1.]])
        a = np.array([[0, 1, 2], [0, 2, 3]])
        b = np.array([[0, 1, 3], [3, 1, 2]])
        pairs = ["pair"]*2
        history = [([1., -2., 3., 1.], x)]
        trial = x+[-.4, .3]

        def run(i, j, canonical):
            return remesh(x, np.roll(a, i, axis=1), pairs, history, x, np.roll(b, j, axis=1),
                          pairs, [1., 1., 2., -3.], trial, .2, 2., canonical=canonical)

        reference = run(0, 0, True)
        for i in range(3):
            for j in range(3):
                self.assertEqual(run(i, j, True), reference)
        with self.assertRaises(ValueError):
            run(0, 0, 1)
