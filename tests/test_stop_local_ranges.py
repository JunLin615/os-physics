import unittest

from benchmarks.stop_chord import study


class LocalRanges(unittest.TestCase):
    def test_early_error_does_not_create_contact(self):
        row = study(steps=8)
        self.assertGreater(row["continuous_critical_gap_m"][1], 440e-9)
        self.assertLess(row["local"]["continuous_critical_gap_m"][1], 440e-9)
        self.assertEqual(row["local"]["continuous_impulse_N_s"], [0., 0.])
        self.assertTrue(all(r["contact"] == "unloaded" for r in row["chord"]["intervals"]))

    def test_sign_and_impulse(self):
        coarse = study(steps=8, gap_m=428e-9)
        self.assertIn("unresolved", {r["contact"] for r in coarse["chord"]["intervals"]})
        self.assertGreater(coarse["local"]["continuous_impulse_N_s"][1], 0.)
        loaded = study(steps=16, gap_m=420e-9)
        low, high = loaded["local"]["continuous_impulse_N_s"]
        self.assertGreater(low, 0.)
        self.assertLess(high, loaded["continuous_impulse_N_s"][1])
        for bound in study(steps=32, gap_m=420e-9)["local"]["continuous_impulse_N_s"]:
            self.assertLessEqual(low, bound)
            self.assertLessEqual(bound, high)
