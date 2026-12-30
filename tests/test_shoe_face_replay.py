import unittest

from benchmarks.shoe_face_replay import compare, replay


class ColdReplay(unittest.TestCase):
    def test_local_energy_and_bisection(self):
        trials = list(compare(parts=(1, 2)))
        self.assertEqual(len(trials), 6)
        for row in trials:
            self.assertNotIn("unresolved", row)
            self.assertLess(row["max_local_J"], 1e-8)
            if row["seed"] and row["parts"] == 1:
                self.assertGreater(row["inward_J"], 12.)
                self.assertGreater(row["max_half_J"], 1.)
                self.assertGreater(row["steps"][0]["area_m2"], 7e-5)
            else:
                self.assertLess(row["peak_departure_K"], 1e-7)
                self.assertLess(row["max_half_J"], 1e-8)
                self.assertAlmostEqual(row["inward_J"], 0.)

    def test_invalid_partition(self):
        for count in (0, True, 1.5):
            with self.assertRaises(ValueError):
                replay([300.]*8, count)
