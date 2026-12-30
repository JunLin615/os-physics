from itertools import combinations
import unittest

import numpy as np

from benchmarks.replay_bulk_defect import archived_displacement, audit


class BulkAction(unittest.TestCase):
    def setUp(self):
        self.model = dict(analysis="unit", calls=1,
                          nodes=[[0,0,0], [1,0,0], [0,1,0], [0,0,1]],
                          cells=[[list(range(12)), np.eye(6).tolist()]], entries=[])
        self.state = dict(dofs=12, displacement_m=[[.25, 0., 0.]]*4,
                          deformed_m=[[x+.25, y, z] for x, y, z in self.model["nodes"]])

    def test_translation(self):
        other = dict(self.model, entries=[[0, 3, -.5]])
        report = audit(self.model, other, self.state)["all_entries"]
        self.assertEqual(report["stored"]["force_error_upper_N"], 0.)
        self.assertEqual(report["current"]["force_error_upper_N"], .125)
        self.assertEqual(report["current"]["signed_quadratic_error_J"], -.015625)
        self.state["deformed_m"].reverse()
        with self.assertRaisesRegex(ValueError, "vertices"):
            audit(self.model, other, self.state)

    def test_edge_registration(self):
        self.model["cells"][0][0] = list(range(30))
        self.state.update(mid_edges=list(combinations(range(4), 2)),
                          mid_displacement_m=[[0., 0., 0.]]*6, dofs=30)
        self.assertEqual(len(archived_displacement(self.model, self.state)), 30)
        self.state["mid_edges"].reverse()
        with self.assertRaisesRegex(ValueError, "midpoint"):
            archived_displacement(self.model, self.state)
