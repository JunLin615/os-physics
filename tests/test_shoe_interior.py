import unittest

from benchmarks.shoe_interior import compare, footprint


class Interior(unittest.TestCase):
    def test_crossing_lines_equal_area(self):
        # Unit right triangle, x>.25 versus y>.25. Overlap has legs .5.
        x = [[0, 0, 0], [1, 0, 0], [0, 1, 0]]
        p = [-1, 3, -1]
        r = footprint(x, [[0, 1, 2]], p, [-1, -1, 3])
        self.assertAlmostEqual(r["extra_m2"], .15625)
        self.assertAlmostEqual(r["missed_m2"], .15625)
        self.assertAlmostEqual(footprint(x, [[0, 1, 2]], p, [0]*3)["extra_m2"], .28125)

    def test_time_error(self):
        a, b = [compare(steps=n) for n in (2, 4)]
        self.assertAlmostEqual(a["switch_error_s"], .159968, places=5)
        self.assertLess(b["switch_error_s"], .08)
        self.assertGreater(b["samples"][1]["max_error_K"], b["samples"][-1]["max_error_K"])
        self.assertLess(max(r["disagreement_m2"] for r in b["samples"]), 6e-8)
