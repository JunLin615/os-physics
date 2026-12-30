import unittest

from benchmarks.feedback_solid_mirror import audit, search


class MirrorDefect(unittest.TestCase):
    def test_reflection_is_not_a_second_solution(self):
        result = audit(search(6, 4, 3, 3.4777366, (7.,)))
        row, = result["rows"]
        self.assertAlmostEqual(row["temperature_difference_K"], .09811057, places=6)
        self.assertLess(row["closure_W"], 1e-13)
        self.assertLess(row["max_abs_W"]["original"], 1e-9)
        self.assertLess(row["max_abs_W"]["clipping"], 1e-12)
        self.assertAlmostEqual(row["max_abs_W"]["elasticity"], 2.0232e-6, delta=1e-9)
        self.assertAlmostEqual(abs(row["residual_W"]), .001492297, delta=1e-8)
        self.assertAlmostEqual(sum(row["signed_W"].values()), row["residual_W"], places=13)

    def test_failed_starts_remain_visible(self):
        result = audit(search(4, 2, 3, 3.4777366, (65.,)))
        self.assertEqual(result["rows"], [])
        self.assertIn("unresolved", result["trials"][0])
