import unittest

from benchmarks.shoe_location import profile, compare


class EdgeProfile(unittest.TestCase):
    def test_islands(self):
        result = profile([0, 1, 2, 3, 4, 5, 6], [-1, 1, 1, -3, 0, 0, 1])
        self.assertEqual(result["isolated_m"], [.5, 2.25])
        self.assertEqual(result["neutral_m"], [[4, 5]])
        self.assertEqual(result["contact_m"], [[.5, 2.25], [5, 6]])
        self.assertEqual(result["length_m"], 2.75)

    def test_touch(self):
        result = profile([0, 1, 2], [1, 0, 1])
        self.assertEqual(result["isolated_m"], [1])
        self.assertEqual(len(result["contact_m"]), 2)
        with self.assertRaises(ValueError):
            profile([0, 0], [1, 2])

    def test_one_second(self):
        data = compare((2, 2, 1))
        self.assertAlmostEqual(data["reference"]["isolated_m"][0], .005048181, places=9)
        self.assertAlmostEqual(data["implicit"]["isolated_m"][0], .005038410, places=9)
