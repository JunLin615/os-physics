import unittest

from benchmarks.fixture_cuts import study


class IndependentLayers(unittest.TestCase):
    def test_nested_and_coarsened(self):
        refined = list(study(target_layers=1, mechanical_layers=2))
        coarsened = list(study(target_layers=2, mechanical_layers=1))
        for a, b in zip(refined, coarsened):
            self.assertLess(a["cut_roundtrip_K"], 1e-12)
            self.assertGreater(b["cut_roundtrip_K"], 1e-6)
            self.assertAlmostEqual(a["cut_W"], b["cut_W"], places=12)
            self.assertLess(abs(b["balance_W"]), 1e-12)
        self.assertGreater(refined[1]["cut_nrad"], 20.)
        self.assertLess(coarsened[1]["cut_nrad"], 20.)

    def test_validation(self):
        for value in (0, 1.1, False):
            with self.assertRaises(ValueError):
                list(study(mechanical_layers=value))
