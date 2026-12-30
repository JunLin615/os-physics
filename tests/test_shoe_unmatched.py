from fractions import Fraction as Q
import itertools
import unittest

from benchmarks.shoe_unmatched import audit, minimum
from benchmarks.shoe_work_shared import capacity


def piece(i, node, status="within"):
    return dict(piece=i, fraction=[0, 1], nodes=[0, 1, 2],
                bary=[[1-node, 0, 0], [node, 0, 0], [0, 0, 0]], status=status,
                source_bin=0, shoe_yz_m=[0, 0], shoe_J=1, platen_J=0, rate=[(0, 1, 1, 1)])


class Unmatched(unittest.TestCase):
    def test_forced_reroute(self):
        left = [piece(1, .5), piece(2, 1, "above")]
        right = [piece(1, .5), piece(2, 0, "below")]
        self.assertEqual(capacity(left, right, .005, 0)["flagged_at_optimum_lower_J"], 1)
        out = audit(left, right, .005, 0)
        self.assertEqual(out["matched_J"], [2, 2])
        self.assertEqual(out["involved_J"], [2, 2])
        self.assertEqual(out["flagged_unmatched_J"], [[0, 0], [0, 0]])

    def test_alternatives_and_loss(self):
        left = [piece(1, 0), piece(2, 0, "above"), piece(3, 1, "below")]
        out = audit(left, [piece(1, 0)], 0, 0)
        self.assertEqual(out["involved_J"], [0, 1])
        self.assertEqual(out["flagged_unmatched_J"], [[1, 2], [0, 0]])
        self.assertEqual(audit([], left, 0, 0)["flagged_unmatched_J"], [[0, 0], [2, 2]])

    def test_every_three_by_three_cost(self):
        grid = list(itertools.product(range(3), range(3, 6)))
        graph = dict.fromkeys(grid, Q(1, 7))
        graph.update({("source", j): Q(1, 7) for j in range(3)})
        graph.update({(j, "sink"): Q(1, 7) for j in range(3, 6)})
        for mask in range(512):
            selected = {edge for i, edge in enumerate(grid) if mask & (1 << i)}
            count = min(sum(e in selected for e in enumerate(p))
                        for p in itertools.permutations(range(3, 6)))
            self.assertEqual(minimum(graph, selected, Q(3, 7)), Q(count, 7))
        with self.assertRaises(ValueError):
            minimum(graph, set(), 1)

    def test_outer_is_not_a_witness(self):
        left = piece(0, 0, "above")
        left["bary"] = [[1, -1, 0], [0, 1, 0], [0, 0, 0]]
        right = piece(1, 0)
        for depth, expected in ((0, [0., 1.]), (1, [.5, .5])):
            out = audit([left], [right], .005, depth)
            self.assertEqual(out["involved_J"], expected)
            self.assertEqual(out["flagged_unmatched_J"][0], expected)
