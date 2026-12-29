from unittest import TestCase

from benchmarks.probe_loading import compare


class ProbeLoading(TestCase):
    def test_lag_and_disturbance(self):
        small, large = (compare(c)[0] for c in (.01, .4))
        self.assertEqual(small["passive_K"], large["passive_K"])
        self.assertGreater(small["probe_K"], 310.)
        self.assertLess(large["probe_K"], 310.)
        self.assertGreater(large["coupon_K"], 310.)
        self.assertLess(large["disturbance_K"], -1.8)

    def test_link_and_reference(self):
        for capacity in (.01, .4):
            previous = 300.
            for row in compare(capacity):
                self.assertAlmostEqual(row["reference_error_K"], 0., places=10)
                self.assertAlmostEqual(row["probe_input_J"], capacity*(row["probe_K"]-previous))
                self.assertAlmostEqual(2*(row["coupon_K"]-300)+capacity*(row["probe_K"]-300), 26.)
                previous = row["probe_K"]
