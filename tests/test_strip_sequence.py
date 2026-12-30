import unittest

from benchmarks.shoe_strip_sequence import path, compare


class Sequence(unittest.TestCase):
    def test_open_translation(self):
        rows = path(True, .2e-6)
        for r in rows[:2]:
            self.assertEqual(r["shear"]["closed_m2"], 0.)
            self.assertEqual(r["shear"]["loss_J"], 0.)
        self.assertGreater(rows[2]["shear"]["closed_m2"], 0.)
        with self.assertRaises(ValueError):
            path(1, .2e-6)

    def test_loaded_translation(self):
        r = compare(False, bins=2)
        self.assertLess(r["peak_offset_m"], 3.05e-6)
        self.assertGreater(r["stages"]["preparation"]["input_J"], 0.)
        self.assertGreater(r["stages"]["all"]["exposure_K"], r["stages"]["return"]["exposure_K"])
        with self.assertRaises(ValueError):
            compare(True, bins=3)
