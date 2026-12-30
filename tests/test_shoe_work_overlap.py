from fractions import Fraction as Q
import unittest

from benchmarks.shoe_work_overlap import overlap


def row(i, a, b, heat=1):
    return dict(piece=i, source_bin=0, shoe_yz_m=[0, 0], fraction=[a, b],
                shoe_J=heat, platen_J=0, nodes=[0, 1, 3])


class Overlap(unittest.TestCase):
    def test_reroute(self):
        # Pairing the long interval with the early piece first blocks the short one.
        left = [row(0, 0, 1), row(1, 0, .25)]
        right = [row(0, 0, .25), row(1, .5, 1)]
        result = overlap(left, right)
        self.assertEqual(result["common_J"], 2)
        self.assertEqual({(p["reference"], p["trial"]) for p in result["pairs"]},
                         {(0, 1), (1, 0)})

    def test_exact_split(self):
        left = [row(0, 0, 1, 1)]
        right = [row(0, 0, .5, Q(1, 3)), row(1, .5, 1)]
        result = overlap(left, right, positive=True)
        self.assertEqual(result["common_J"], 1)
        self.assertEqual(result["trial_only_J"], Q(1, 3))
        self.assertEqual(result["reference_only_J"], 0)

    def test_touch_and_group(self):
        left = [row(0, 0, .5)]
        right = [row(0, .5, 1)]
        self.assertEqual(overlap(left, right)["common_J"], 1)
        self.assertEqual(overlap(left, right, positive=True)["common_J"], 0)
        for key, value in (("source_bin", 1), ("shoe_yz_m", [0, 1]), ("nodes", [0, 3, 2])):
            changed = [dict(left[0], **{key: value})]
            self.assertEqual(overlap(left, changed, same_nodes=True)["common_J"], 0)
            self.assertEqual(overlap(left, changed)["common_J"], int(key == "nodes"))

    def test_missing_or_duplicate(self):
        item = row(0, 0, 1)
        self.assertEqual(overlap([], [item])["trial_only_J"], 1)
        with self.assertRaises(ValueError):
            overlap([item, item], [])
