import unittest

from os_physics import bench, posts


class Seats(unittest.TestCase):
    def test_registered_overlap(self):
        job = posts.example(.001)
        job["assembly"]["thermal"]["capacity_law"] = dict(
            pad=dict(reference_K=300, slope_J_m3K2=500, range_K=[290, 320]))
        data = bench.solve(**dict(job, max_extensions=0))["mount"]["result"]
        self.assertAlmostEqual(sum(data["capacity_J_K"]), 6.4)
        for row in data["history"]:
            self.assertLess(abs(row["imbalance_J"]), 1e-7)
            seats = row["structure"]["joints"]
            self.assertAlmostEqual(sum(s["force_on_a_N"][2] for s in seats), 2*2700e-6*9.81)
            self.assertAlmostEqual(seats[0]["overlap"]["area_m2"], .00009)
        self.assertGreater(data["history"][9]["structure"]["joints"][0]["heat_a_to_b_W"], 0)

    def test_bad_area(self):
        job = posts.example()
        job["assembly"]["joints"][0]["overlap_m2"] = 1e-6
        with self.assertRaisesRegex(ValueError, "overlap"):
            bench.solve(**job)
