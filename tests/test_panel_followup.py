import unittest

from benchmarks.panel_followup import inputs, plan, subset


class FollowUp(unittest.TestCase):
    def test_combinations(self):
        fits = [dict(unresolved="iteration"), dict(joint=dict(feasible=False))]
        data, excluded, unresolved = inputs(fits, [.001, .005, .1], [.005])
        self.assertEqual(plan(data), [])
        self.assertEqual(excluded, ["model_1"])
        self.assertEqual(unresolved[0]["model"], "model_0")
        fits.extend(dict(ny=8, nz=4, depth_contrast=.5, wire_J_K=.002, lag_s=lag,
                         joint=dict(feasible=True, bias_K=[0., 0.])) for lag in (0., .003))
        data, excluded, unresolved = inputs(fits, [.001, .005, .02, .1], [.005])
        rows = plan(data)
        self.assertEqual(len(rows), 4)
        self.assertTrue(all(r["first_overlap"] is None for r in rows))
        picked = subset(data, [0, 2, 3])
        self.assertEqual(picked["times_s"], [.001, .02, .1])
        self.assertEqual(picked["models"]["model_2"]["delayed_K"][0][0], 0.)

    def test_identical(self):
        row = dict(bias_K=[0., 0.], step_K=[1., 2., 3.], delayed_K=[[0., 1., 2.]])
        case = dict(source="synthetic", times_s=[1., 2., 3.], jump_s=[1.],
                    shared_time=False, relative=.05, allowance_K=.001, models=dict(a=row, b=row))
        only, = plan(case)
        self.assertEqual(only["first_overlap"], [0., 0.])
        self.assertEqual(only["limiting"][0]["models"], ["a", "b"])
