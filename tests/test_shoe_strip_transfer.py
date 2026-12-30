import unittest

from benchmarks.shoe_strip_transfer import replay, rocking


class RockingExchange(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.rows = rocking()

    def test_registered_contact_and_energy(self):
        a = replay(self.rows, bins=2)
        b = replay(self.rows, bins=4, frozen=True)
        self.assertTrue(a["pair_exceeded"])
        self.assertGreater(a["target_J_K"], 0.)
        self.assertEqual(a["target_J_K"], b["target_J_K"])
        for r in (a, b):
            self.assertEqual(r["uncovered_J"], 0.)
            self.assertEqual(r["uncovered_J_K"], 0.)
            self.assertLess(abs(r["exchange_weight_defect_J_K"]), 1e-17)
            self.assertLess(abs(r["source_defect_J"]), 1e-20)
            for row in r["history"]:
                for key in ("exchange_defect_J", "shoe_defect_J", "platen_defect_J"):
                    self.assertLess(abs(row[key]), 1e-20)

    def test_reversal_and_zero_transfer(self):
        warm = replay(self.rows, bins=1, shoe_K=.01)
        cool = replay(self.rows, bins=1, platen_K=.01)
        self.assertGreater(warm["shoe_out_J"], 0.)
        self.assertLess(cool["shoe_out_J"], 0.)
        off = replay(self.rows, bins=1, slope_W_KN=0., shoe_K=.01)
        self.assertEqual(off["shoe_out_J"], 0.)
        self.assertEqual(off["work_J"], warm["work_J"])
        with self.assertRaises(ValueError):
            replay(self.rows, slope_W_KN=-1.)
