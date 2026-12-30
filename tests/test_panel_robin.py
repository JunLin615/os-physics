import unittest

from benchmarks.panel_robin import compare
from benchmarks.panel_strip import step


class Robin(unittest.TestCase):
    def test_ideal_limit(self):
        row = compare(128, h=0, tau=1e-8, method="quadratic")
        ideal, err = step(.1, (.55, .95), modes=256)
        self.assertLess(abs(row["intervals"][0]["end_rise_K"]-ideal), err+1e-6)

    def test_two_spaces(self):
        ref = compare(128)
        q = compare(32, method="quadratic")
        for a, b in zip(ref["intervals"], q["intervals"]):
            self.assertLess(abs(a["end_rise_K"]-b["end_rise_K"]), a["tail_K"])
        self.assertTrue(.0248 < ref["hot_s"][0] < q["hot_s"][0]
                        < q["hot_s"][1] < ref["hot_s"][1] < .0251)

    def test_missed_alarm_and_delayed_peak(self):
        row = compare(4, method="registered")
        self.assertEqual(row["lumped"]["hot_s"], [0., 0.])
        self.assertGreater(row["consistent"]["hot_s"][0], .013)
        q = compare(32, threshold=.49915, method="quadratic")
        self.assertLess(q["intervals"][0]["end_rise_K"], .49915)
        self.assertGreater(q["hot_s"][0], .00008)
        with self.assertRaises(ValueError):
            compare(4, tau=0)
