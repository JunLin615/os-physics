import unittest

from benchmarks.panel_switch_bins import relaxation, study


class SwitchBins(unittest.TestCase):
    def test_constant_switch_response(self):
        x = dict(step_K=[1., 1.], delayed_K=[[0., 0.]]*3, bias_K=[0., 0.])
        y = dict(x, step_K=[1., 2.])
        row = relaxation(x, y, 0, 0, 2, 0., .25)
        self.assertEqual(row["relaxed_gap_K"], [.5, .5])
        self.assertTrue(row["separated"])
        row = relaxation(x, y, 0, 0, 2, 0., .5)
        self.assertFalse(row["separated"])

    def test_fixed_gain_cap(self):
        # A constant gain cannot change the ratio of the two readings.
        a = dict(step_K=[1., 1.], delayed_K=[[0., 1.], [0., 1.], [0., 0.]], bias_K=[0., 0.])
        b = dict(a, step_K=[1., 1.5])
        self.assertTrue(relaxation(a, b, 0, 0, 2, .5, 0., cap=0.)["separated"])
        self.assertFalse(relaxation(a, b, 0, 0, 2, .5, 0.)["separated"])

    def test_interior(self):
        # At gains .5 and 1.5, delayed values [.25, .75] within
        # both ranges reach the second model at constant unit gain.
        a = dict(step_K=[1., 2.], delayed_K=[[.5, 1.], [0., .5], [0., 0.]], bias_K=[0., 0.])
        b = dict(step_K=[.75, 1.75], delayed_K=[[.4, .9], [0., .5], [0., 0.]], bias_K=[0., 0.])
        row = relaxation(a, b, 0, 0, 2, .5, .0625)
        self.assertEqual(row["relaxed_gap_K"], [-.125, -.125])
        with self.assertRaises(ValueError):
            relaxation(a, b, 1, 0, 0, .5, 0.)
        with self.assertRaises(ValueError):
            list(study(dict(jump_s=[.2, .1, .4]), 2))
