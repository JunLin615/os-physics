import unittest

from benchmarks.feedback_solid_joint import common_history


class CommonHistory(unittest.TestCase):
    def test_hidden_interaction(self):
        a = dict(times_s=[0., 1., 2.], midpoint_K=[300., 301., 302.])
        b = dict(times_s=[0., .5, 1., 1.5, 2.], midpoint_K=[300., 300., 302., 303., 302.])
        d = dict(b, midpoint_K=[300., 310., 300., 310., 302.])
        result = common_history([a, b, a, d])
        self.assertEqual(result["aligned_depth_pairs"], [True, True])
        self.assertEqual(result["nested_time_pairs"], [True, True])
        self.assertEqual(result["differences_K"]["interaction"], [0., -2., 0.])
        self.assertEqual(result["peak_times_s"]["interaction"], 1.)

    def test_collapsed_times(self):
        path = dict(times_s=[0., 0.], midpoint_K=[300., 301.])
        self.assertIn("unresolved", common_history([path]*4))
