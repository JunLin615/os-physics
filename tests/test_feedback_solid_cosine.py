import unittest

from benchmarks.feedback_solid_cosine import mean_rise, compare


class PrismMean(unittest.TestCase):
    def test_uniform_plate(self):
        # 0.1 W over 0.5 mm², thickness 1 mm, k = 100 W/(m K).
        row = mean_rise(.1, 12, width=1.)
        self.assertAlmostEqual(row["rise_K"], 2.)
        self.assertAlmostEqual(row["tail_K"], 0.)

    def test_tail(self):
        previous = mean_rise(.1, 0)
        for cutoff in (4, 32, 128, 256, 1024):
            row = mean_rise(.1, cutoff)
            self.assertGreater(row["rise_K"], previous["rise_K"])
            self.assertLess(row["rise_K"]+row["tail_K"], previous["rise_K"]+previous["tail_K"])
            previous = row
        self.assertLess(previous["tail_K"], .00002)
        with self.assertRaises(ValueError):
            mean_rise(.1, 12, width=1.1)

    def test_nested_tetrahedra(self):
        low, high = [compare(n, n, 1., 1.) for n in (2, 4)]
        self.assertLess(low["rise_K"], high["rise_K"])
        self.assertGreater(high["truncated_minus_mesh_K"], 3.)
