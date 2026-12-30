from fractions import Fraction as F
import unittest

from benchmarks.fin_code_replay import replay


class Replay(unittest.TestCase):
    def test_held_tie(self):
        rows = [[0], [1], [10], [10]]
        a = replay(rows, [[1]], 4, 0)
        self.assertTrue(a["feasible"])
        self.assertEqual(a["changes"], [])
        self.assertFalse(replay(rows, [[1]], 4, 0, margin=1)["feasible"])
        self.assertTrue(replay(rows, [[1]], 4, "1e-5", margin=1)["feasible"])

    def test_contradictory_ties(self):
        rows = [[1,2], [2,1], [0,0]]
        self.assertTrue(replay(rows,[[1],[1]],3,F(1,640),units=2)["feasible"])
        self.assertFalse(replay(rows,[[1],[1]],3,F(1,640),units=2,margin=1)["feasible"])
        rows[1][1] = 3
        self.assertFalse(replay(rows,[[1],[1]],3,F(1,640),units=2)["feasible"])

    def test_phase_and_units(self):
        for kwargs in (dict(units=0),dict(margin=-1),dict(units=1,margin=4)):
            with self.assertRaises(ValueError):
                replay([[0],[1]],[[1]],4,0,**kwargs)
        with self.assertRaises(ValueError):
            replay([[0]]*6, [[1,3]],4,0)
