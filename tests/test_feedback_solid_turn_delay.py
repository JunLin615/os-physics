import unittest

from benchmarks.feedback_solid_turn_delay import passages, study, track


class TurnDelay(unittest.TestCase):
    def test_hits_and_recrossings(self):
        self.assertEqual(passages([0, 1, 2, 3, 4], [-1, 0, 1, -1, 1], 0),
                         [[1, 1], [2, 3], [3, 4]])
        self.assertEqual(passages([0, 1], [1, 2], 0), [])
        self.assertIn("unresolved", track({"unresolved": "missing"}, .001, [1]))

    def test_graded_history(self):
        turn = study(4, 2, 3, rise=10., vertical=1.5)
        result = track(turn, .0001, [2])
        self.assertAlmostEqual(result["start_W"]+result["target_W"], 2*turn["moving"]["incident_W"])
        self.assertEqual(len(result["paths"]), 2)
        for path in result["paths"]:
            self.assertEqual(len(path["legs"]), 2)
            self.assertEqual(len(path["midpoint_K"]), 5)
            self.assertAlmostEqual(path["times_s"][-1], .0002)
            self.assertLess(path["legs"][-1]["max_nodal_defect_J"], 1e-12)
        turn["nodes_m"][0][0] += 1e-8
        with self.assertRaises(ValueError):
            track(turn, .0001, [2])
