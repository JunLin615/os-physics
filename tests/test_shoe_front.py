import unittest

from benchmarks.shoe_front import compare, stroke


class Stroke(unittest.TestCase):
    def test_uniform(self):
        for p in (-1., 0., 1., 2., 3.):
            row = stroke([[[0, 0, p], [1, 0, p], [0, 2, p]]],
                         travel_m=1., kt_Pa_m=2., mu=1.)
            for r in [row["clipped"], *row["centroids"]]:
                self.assertAlmostEqual(r["sliding_m2"], float(0 < p < 2))
                self.assertAlmostEqual(r["mean_sliding_m2"], .5 if p == 1 else 0.)
                self.assertAlmostEqual(r["stored_J"], min(max(p, 0), 2)**2/4)
                self.assertAlmostEqual(r["dissipated_J"], .5 if p == 1 else 0.)

    def test_two_cuts_and_diagonals(self):
        # Unit square with p=3y-1, unit yield. Sliding for 1/3 < y < 2/3.
        a, b, c, d = [0, 0, -1], [1, 0, 2], [1, 1, 2], [0, 1, -1]
        for tri in ([[a, b, c], [a, c, d]], [[a, b, d], [d, c, b]]):
            r = stroke(tri, travel_m=1., kt_Pa_m=1., mu=1., levels=[0, 6])
            exact = r["clipped"]
            self.assertAlmostEqual(exact["contact_m2"], 2/3)
            self.assertAlmostEqual(exact["compression_N"], 2/3)
            self.assertAlmostEqual(exact["sliding_m2"], 1/3)
            self.assertAlmostEqual(exact["mean_sliding_m2"], 1/6)
            self.assertAlmostEqual(exact["dissipated_J"], 1/18)
            self.assertAlmostEqual(exact["stored_J"], 2/9)
            self.assertEqual(r["centroids"][0]["sliding_m2"], 0.)
            self.assertAlmostEqual(r["centroids"][1]["dissipated_J"], 1/18, delta=.0002)

    def test_frozen_recalculation(self):
        failed, row = compare(1, fractions=[.5], capacities=[0., 1e6])
        self.assertIn("unresolved", failed)
        for run in row["runs"]:
            self.assertIn("duration_s", run["final"]["hot"])
            for hold in run["holds"]:
                self.assertLess(abs(hold["stroke"]["area_difference_m2"]), 1e-12)
                self.assertLess(abs(hold["stroke"]["force_residual_N"]), 1e-7)
