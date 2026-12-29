import unittest
from unittest.mock import patch

import numpy as np

from benchmarks.shoe_schedule import pulses


def linear(rise, bath):
    # Constant extraction and injection with unit heat capacity per node.
    rate = np.full_like(rise, 1000. if bath == 320 else -1000.)
    return rate, rate.sum(), 0.


class PulseTiming(unittest.TestCase):
    @patch("benchmarks.shoe_face_rates.rates", return_value=linear)
    def test_repeated_crossings(self, _):
        rows = pulses([320.5]*8, hold_s=.001, delay_s=.0001, width_change_s=.0001)
        self.assertEqual(len(rows), 9)
        for row in rows:
            d, w = row["centre_delay_s"], row["width_change_s"]
            self.assertEqual(len(row["holds"]), 7)
            self.assertAlmostEqual(row["times_s"][-1], .007)
            t = 320.5
            hot = 0.
            for i, (h, duration) in enumerate(zip(row["holds"], row["durations_s"])):
                if i % 2:
                    self.assertAlmostEqual(duration, .001+w)
                    centre = (row["times_s"][i]+row["times_s"][i+1])/2
                    self.assertAlmostEqual(centre, (i+.5)*.001+d)
                end = t+(1000 if i % 2 else -1000)*duration
                self.assertAlmostEqual(h["end_K"][0], end)
                self.assertAlmostEqual(h["cumulative_inward_J"], 8*(end-320.5))
                hot += min(duration, max(0., (max(t, end)-320)/1000))
                t = end
            lo, hi = row["final"]["hot"]["duration_s"]
            self.assertLessEqual(lo-1e-13, hot)
            self.assertGreaterEqual(hi+1e-13, hot)
            # A crossing on a step boundary can leave two leaves undecided.
            self.assertLessEqual(hi-lo, 2*7*.000125/2**20+1e-14)
            if d and w:
                self.assertAlmostEqual(row["interaction"]["inward_J"], 0.)

    @patch("benchmarks.shoe_face_rates.rates", return_value=linear)
    def test_incomplete_exposure(self, _):
        from benchmarks.shoe_tolerance import hot_time
        calls = []

        def evaluate(*args):
            calls.append(1)
            if len(calls) == 2:
                raise RuntimeError("missing crossing")
            return hot_time(*args)

        with patch("benchmarks.shoe_schedule.hot_time", evaluate):
            rows = pulses([320.5]*8, cycles=1, width_change_s=0.)
        self.assertEqual(len(rows), 3)
        self.assertIn("hot_unresolved", rows[0]["holds"][1])
        self.assertNotIn("hot", rows[0]["final"])
        self.assertIn("hot", rows[0]["holds"][-1])
        self.assertIn("inward_J", rows[1]["minus_nominal"])
        self.assertNotIn("hot_s", rows[1]["minus_nominal"])

    def test_order(self):
        for kw in (dict(cycles=0), dict(delay_s=.00095), dict(width_change_s=.00096),
                   dict(hold_s=np.nan), dict(method="RK45")):
            with self.assertRaises(ValueError):
                pulses([300.]*8, **kw)
