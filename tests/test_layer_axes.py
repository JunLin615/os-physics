from copy import deepcopy
import unittest

from benchmarks.layer_axes import capture, contrast, replay


class PrincipalAxes(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = capture(3)

    def test_exact_replay(self):
        self.assertEqual(len(self.rows), 12)
        for row in contrast(self.rows, self.rows):
            self.assertEqual(row["delta_m3"], [0.]*4)

    def test_reversed_directions(self):
        for row in self.rows:
            axis = [[[-x for x in vector] for vector in tet] for tet in row["axis"]]
            self.assertEqual(replay(row, axis=axis), row["actual"])

    def test_unmatched_or_unreproducible(self):
        other = deepcopy(self.rows)
        other[0]["active"].append(False)
        self.assertIn("unresolved", contrast(self.rows, other)[0])
        with self.assertRaises(ValueError):
            contrast(self.rows, self.rows[:-1])
        other[1]["actual"] = -1.
        with self.assertRaises(ArithmeticError):
            contrast(other, self.rows)
