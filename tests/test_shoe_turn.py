import unittest

from benchmarks.shoe_turn import locate, study


class WarmTurn(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.warm = study()["trials"][2]["end_K"]

    def test_mixture(self):
        report = locate(self.warm)
        self.assertAlmostEqual(report["turn"]["consistent_fraction"], .32619609, places=6)
        self.assertGreater(report["slopes_per_K"][0], 0.)
        self.assertLess(report["slopes_per_K"][1], 0.)
        self.assertLess(report["substitution_J"], 1e-9)

    def test_refined_duration(self):
        report = locate(self.warm, divisions=2, fraction=0.)
        self.assertEqual(report["corner_index"], 8)
        self.assertAlmostEqual(report["turn"]["step_s"], 4.037935, places=5)
        self.assertLess(report["slopes_s_K"][0], 0.)
        self.assertGreater(report["slopes_s_K"][1], 0.)
        self.assertLess(report["substitution_J"], 1e-9)

    def test_bounds(self):
        for kw in (dict(spacing_K=0.), dict(fraction=1.1), dict(divisions=0)):
            with self.assertRaises(ValueError):
                locate(self.warm, **kw)
