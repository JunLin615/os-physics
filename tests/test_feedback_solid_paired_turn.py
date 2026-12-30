import unittest

from benchmarks.feedback_solid_paired_turn import study


class PairedTurn(unittest.TestCase):
    def test_pair_and_assembly(self):
        result = study(4, 2, 3, rise=10.)
        self.assertNotIn("unresolved", result)
        self.assertLess(result["assembly_error_K"], 1e-7)
        self.assertLess(result["residual_W"], 1e-9)
        self.assertLess(result["assembly_error_m"], 1e-12)
        self.assertLess(result["moving"]["singular"][-1], 1e-6)
        self.assertGreater(result["moving"]["singular"][-2], .5)
        self.assertGreater(result["difference_K"], .01)
        self.assertAlmostEqual(result["moving"]["incident_W"]-result["pair"]["incident_W"], .001)

    def test_unresolved_neighbors_keep_fold(self):
        result = study(4, 2, 3, rise=14., offset=0.)
        self.assertIn("unresolved", result)
        self.assertIn("moving", result)
