import unittest

from benchmarks.panel_cooling import compare, pulse, study


class Cooling(unittest.TestCase):
    def test_late_gain_stops(self):
        # R(t)=t, switch off at 4 and read at 2, 4, 6 and 8.
        model = dict(step_K=[2., 4., 6., 8.], delayed_K=[
            [1., 3., 5., 7.], [0., 0., 2., 4.], [0., 0., 0., 0.]], bias_K=[0., 0.])
        cooled = pulse(model, 1, 1)
        self.assertEqual(cooled["step_K"], [2., 4., 4., 4.])
        self.assertEqual(cooled["delayed_K"], [[1., 3., 3., 3.]])
        # A jump exactly at switch-off contributes nothing.
        self.assertEqual(pulse(model, 1, 2)["delayed_K"][1], [0.]*4)
        data = dict(models=dict(a=model, b=model), jump_s=[1., 4., 8.],
                    relative=.05, allowance_K=.00025)
        result = compare(data, 2, 1)
        self.assertEqual(len(result["checks"]), 1)
        self.assertEqual(result["smallest_found"], [0., 0.])

    def test_no_comparison(self):
        r = study([dict(joint=dict(feasible=False))], [1., 2., 3.], [1.], [2.])
        self.assertEqual(r["reports"][0]["checks"], [])
        with self.assertRaises(ValueError):
            study([], [1., 2., 3.], [3.], [2.])
