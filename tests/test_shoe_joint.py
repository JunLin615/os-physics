import unittest

from benchmarks.shoe_joint import interaction, study


class JointWindow(unittest.TestCase):
    def test_equal_durations_hide_opposite_errors(self):
        first = [(0., .5)]
        second = [(.5, 1.)]
        row = interaction(first, second, second, first)
        self.assertEqual(row["signed_s"], 0.)
        self.assertEqual(row["absolute_s"], 2.)
        self.assertEqual(row["coarse_time_s"], 1.)
        self.assertEqual(row["fine_time_s"], 1.)
        self.assertEqual(interaction(first, first, [], [])["absolute_s"], 0.)

    def test_unmatched(self):
        result = study(counts=(1,), dense=16)
        a, b = result["meshes"]
        self.assertEqual(len(a["reference_s"]), 1)
        start, end = a["reference_s"][0]
        self.assertTrue(.25 < start < end < .5)
        self.assertEqual(b["reference_s"], [(.25, 1.)])
        row = result["comparisons"][0]
        self.assertAlmostEqual(row["sampled_s"]["absolute_s"], end-start)
        self.assertIn("implicit_s", row)

    def test_validation(self):
        with self.assertRaises(ValueError):
            study(counts=(3,))
        result = study(point_m=(.02, -.001, .0037), counts=(1,), dense=2)
        self.assertEqual(result["comparisons"], [])
        for mesh in result["meshes"]:
            self.assertIn("unresolved", mesh)
