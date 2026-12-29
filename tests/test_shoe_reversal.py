import unittest

from benchmarks.shoe_reversal import compare
from benchmarks.shoe_restart import coupon, reference


class Reversal(unittest.TestCase):
    def test_pair_missed(self):
        r = compare(counts=(1, 4, 8))
        a, b = r["reference"]["switch_s"]
        self.assertAlmostEqual(b-a, .04397331, places=6)
        one, four, eight = r["trials"]
        for trial in (one, four):
            self.assertEqual(trial["switches_s"], [])
            self.assertNotIn("errors_s", trial)
            self.assertGreater(trial["half_Pa"], 0.)
        self.assertAlmostEqual(eight["open_s"], .016882, places=5)
        self.assertLess(eight["half_Pa"], 0.)

    def test_equilibrium_and_split(self):
        model, node = coupon()
        mesh = model["structure"]
        r = reference(mesh, baths=[(.4, 310.), (1., 310.)], sample_s=[.4, .6])
        self.assertAlmostEqual(r["heat_J"], 0., places=10)
        for sample in r["samples"]:
            self.assertAlmostEqual(max(sample["temperature_K"]), 310., places=10)
        results = [reference(mesh, watch=node, gap_m=5.15e-6, baths=schedule)
                   for schedule in [[(1., 300.)], [(.4, 300.), (1., 300.)]]]
        self.assertAlmostEqual(*(x["switch_s"][0] for x in results), places=8)
        self.assertAlmostEqual(*(x["heat_J"] for x in results), places=8)
        with self.assertRaises(ValueError):
            reference(mesh, baths=[(.4, 300.), (.4, 310.), (1., 310.)])
