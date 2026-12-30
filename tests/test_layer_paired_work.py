from fractions import Fraction as Q
import unittest
import numpy as np

from benchmarks.layer_paired_work import loads, paired
from benchmarks.layer_width import extreme
from os_physics import mesh


class CommonTrace(unittest.TestCase):
    def test_uniform(self):
        # On a triangle of area 1/2, uniform pressure 6 has edge
        # reactions -1 and vanishing vertex reactions.
        x = np.array([[0., 0., 0.], [0., 1., 0.], [0., 0., 1.]])
        result = dict(stress_points={f"0-{i}": dict(stress_Pa=[6.]) for i in range(3)},
                      reaction_N=[[0.]]*3, mid_edges=[[0, 1], [1, 2], [0, 2]],
                      mid_reaction_N=[[-1.]]*3)
        direct, work = loads(x, {0: [0, 1, 2]}, result)
        self.assertEqual(direct, work)
        self.assertEqual(sum(work.values()), 3)

    def test_boundary(self):
        grid = mesh.solve([2, 4, 4], [.02, .01, .01], "plate")
        faces = dict(enumerate(grid["faces"]["x-"]))
        from collections import defaultdict
        rows = list(paired(2, 4, np.array(grid["nodes_m"]), faces, defaultdict(Q), defaultdict(Q)))
        self.assertEqual([r.get("reason") for r in rows], ["centroid", "area", None])
        self.assertEqual(rows[-1]["difference_Pa"], [0, 0])

    def test_near_tie(self):
        matrix = np.array([[Q(1), Q(1)]])
        target = np.array([Q(1)])
        tiny = Q(1, 2**100)
        for sign in (-1, 1):
            value, _ = extreme(matrix, target, np.array([Q(1), 1+sign*tiny]))
            self.assertEqual(value, min(Q(1), 1+sign*tiny))
