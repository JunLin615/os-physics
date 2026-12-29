from unittest.mock import patch
import unittest

import numpy as np

from benchmarks.shoe_reentry import reentry


def rates(rise, bath):
    rate = np.full_like(rise, -1000. if bath == 290 else 100.)
    return rate, rate.sum(), 0.


@patch("benchmarks.shoe_face_rates.rates", return_value=rates)
class DelayEdges(unittest.TestCase):
    def test_two_edges(self, _):
        # 0.961 ms to cool to threshold, 0.1 K rise during the pulse.
        result = reentry([320.961]*8, .001, .0001, depth=8)
        self.assertIn(0., result["reentry_delays_s"])
        self.assertEqual(len(result["opposite_signs"]), 2)
        for pair in result["opposite_signs"]:
            exact = [-39e-6, 61e-6][pair["edge"]]
            a, b = pair["delays_s"]
            self.assertLess(a, exact)
            self.assertGreater(b, exact)
            self.assertAlmostEqual(b-a, .0001/256)
        self.assertTrue(all(-39e-6 < t < 61e-6 for t in result["reentry_delays_s"]))

    def test_exact_hit_and_missing_second_hold(self, _):
        hit = reentry([321.]*8, .001, .0001, depth=4)
        self.assertEqual(hit["samples"][1]["holds"][0]["sign"], 0)
        self.assertEqual(hit["reentry_delays_s"], [])
        self.assertEqual(hit["opposite_signs"], [])

        def fail(rise, bath):
            if bath == 320:
                raise RuntimeError("warm restart")
            return rates(rise, bath)

        with patch("benchmarks.shoe_face_rates.rates", return_value=fail):
            rows = reentry([320.961]*8, .001, .0001, depth=3)
        self.assertEqual(len(rows["opposite_signs"]), 1)
        for row in rows["samples"]:
            self.assertEqual(len(row["holds"]), 1)
            self.assertEqual(row["unresolved"], "warm restart")
        self.assertEqual(rows["reentry_delays_s"], [])
