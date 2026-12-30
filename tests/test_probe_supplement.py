import unittest

from benchmarks.probe_supplement import vertices, study


class ExtraReading(unittest.TestCase):
    def test_exact_polygon(self):
        self.assertEqual(vertices([300, 302], [(0, 0), (1, 1)], 0), [(2, 300)])
        with self.assertRaises(ValueError):
            vertices([300, 300], [(0, 1), (0, 1)], 1)

    def test_same_run_new_allowance(self):
        at = [0., .005, .018]
        self.assertFalse(study(starts=at)["best"]["separated"])
        out = study(starts=at, error=.00008)
        self.assertEqual(out["best"]["start_s"], .018)
        self.assertTrue(out["best"]["separated"])
        self.assertFalse(study(run=0, starts=at, error=0.)["best"]["separated"])
