import unittest

from benchmarks.shoe_strip_gate import compare


class Gate(unittest.TestCase):
    def test_identity(self):
        r = compare(1, 1, ((2, 0),), fixed=True)["cases"][0]
        for x in r["exposure_change_K"].values():
            self.assertEqual(x, 0.)
        self.assertEqual(*r["source_J"])

    def test_balance(self):
        r = compare(schedules=((2, 0),), fixed=True)["cases"][0]
        for row in r["by_thermal_mechanical"]:
            for item in row:
                self.assertLess(abs(item["transfer_defect_J"]), 1e-18)
                self.assertLess(abs(item["balance_defect_J"]), 1e-18)
        diff = r["exposure_change_K"]
        self.assertGreater(diff["thermal"], 0.)
        self.assertAlmostEqual(diff["thermal"]+diff["mechanical"]+diff["interaction"],
                               diff["total"], delta=1e-18)
        with self.assertRaises(ValueError):
            compare(width_m=.011)
