import unittest

from benchmarks.feedback_pair_boxes import clusters, scan


class Boxes(unittest.TestCase):
    def test_candidates_survive(self):
        row = scan(5)
        self.assertFalse(row["unvisited"])
        self.assertGreater(sum(row["excluded"].values()), 0)
        self.assertEqual(row["checked"], 1+4*(len(row["retained"])+sum(
            row["excluded"].values())-1)//3)
        for t, f in ((310.107172, .266725891), (314.869659, .372503922),
                     (315.422573, .382017366), (323.155894, .6349204179)):
            self.assertTrue(any(a <= t <= b and c <= f <= d for a, b, c, d in row["retained"]))

    def test_budget(self):
        row = scan(12, 1)
        self.assertFalse(row["retained"])
        self.assertEqual(len(row["unvisited"]), 4)
        self.assertEqual(sum((b-a)*(d-c) for a, b, c, d in row["unvisited"]), 60.)
        with self.assertRaises(ValueError):
            scan(-1)

    def test_diagonal_touch(self):
        groups = clusters([[1, 2, 0, 1], [2, 3, 1, 2], [4, 5, 2, 3]])
        self.assertEqual([g["count"] for g in groups], [2, 1])
        self.assertEqual(groups[0]["share"], [0, 2])
