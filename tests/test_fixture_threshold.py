import unittest

from benchmarks.fixture_threshold import Fixture, crossing


class Threshold(unittest.TestCase):
    def test_crossing_and_no_bracket(self):
        f = Fixture(1, 4, 12)
        r = crossing(f, 20., (300.098, 300.102))
        self.assertAlmostEqual(r["crossing_K"], 300.10036138, places=7)
        self.assertAlmostEqual(r["samples"][-1]["tilt_nrad"], 20., places=5)
        no = crossing(f, 25., (300.098, 300.102))
        self.assertEqual(no["unresolved"], "no sign bracket")
        self.assertEqual(len(no["samples"]), 2)
