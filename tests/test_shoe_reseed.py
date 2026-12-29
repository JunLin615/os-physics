import unittest
from unittest.mock import patch

import numpy as np

from benchmarks.shoe_alignment import implicit
from benchmarks.shoe_restart import coupon
from benchmarks.shoe_reseed import compare, join, paths, segment, study


class Reseed(unittest.TestCase):
    def test_restart_keeps_thermal_state(self):
        model, _ = coupon(gap_m=5.04e-6)
        cold = segment(model, model["initial_K"], 1, 290., 0.)
        warm = segment(model, cold["temperature_K"], 1, 320., 5e7)
        restarted = join(model, cold, warm, (.25, .75))
        original = implicit((2,2,1), [0., .5, 1.], (.25, .75), 5.04, 0.)
        np.testing.assert_allclose(restarted["area_history"]["signed_pressure_Pa"],
                                   original["area_history"]["signed_pressure_Pa"],
                                   rtol=0., atol=.01)

    def test_moving_front(self):
        def series(start, end):
            return dict(frame="bar", a=dict(nodes_m=[[0,0,0],[1,0,0],[0,1,0]],
                                            triangles=[[0,1,2]]),
                        area_history=dict(times_s=[0.,1.], window_s=[0.,1.],
                                          signed_pressure_Pa=[[start]*3, [end]*3]))
        # On a half square metre, disjoint first and last quarters.
        result = compare(series(1,-3), series(-3,1))
        self.assertAlmostEqual(result["disagreement_m2_s"], .25)
        self.assertAlmostEqual(result["net_m2_s"], 0.)

    @patch("benchmarks.shoe_reseed.segment", side_effect=[
        RuntimeError("cold"), {"temperature_K": [306.]},
        RuntimeError("first warm"), RuntimeError("second warm")])
    def test_all_failed(self, run):
        rows = paths({"initial_K": [310.]}, 1, (0., 1.), (0.,1.), None)
        self.assertEqual([r["unresolved"] for r in rows["trials"]],
                         ["cold", "cold", "first warm", "second warm"])
        self.assertEqual(rows["pairs"], [])
        self.assertEqual(run.call_args.args[1], [306.])

    def test_invalid_counts(self):
        with self.assertRaises(ValueError):
            list(study(dense=3))
        with self.assertRaises(ValueError):
            list(study(seeds=(0., 0.)))
