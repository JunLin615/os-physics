import unittest

from benchmarks.fin_jitter import limit


class Jitter(unittest.TestCase):
    def test_boundary(self):
        # Three different codes need two refreshes between first and last,
        # strictly more than a period apart in available read span.
        self.assertEqual(limit([0,10,20], [[1],[2],[3]], 24, fixed=True)["radius_us"],3)
        self.assertEqual(limit([0,10,20], [[1],[2],[3]], 24)["radius_us"],0)
        self.assertEqual(limit([0,10,20], [[1],[2],[3]], 28, fixed=True),
                         dict(excluded_through_us=4))

    def test_stagger(self):
        rows = [[1,1],[3,1],[3,3]]
        for separate,radius in [(True,1),(False,3)]:
            self.assertEqual(limit([0,10,20],rows,24,separate)["radius_us"],radius)

    def test_irregular(self):
        rows = [[1],[4],[8]]
        self.assertEqual(limit([0,10,25],rows,24)["radius_us"],0)
        with self.assertRaises(ValueError):
            limit([0,10,10],rows,24)
