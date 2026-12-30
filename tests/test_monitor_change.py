import json
from pathlib import Path
import unittest

from os_physics import solve


class Change(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/monitor_change.json").read_text())

    def test_shared_clock(self):
        a = solve(self.case)
        self.assertAlmostEqual(a["interval_rad"][0]*1e6, -.065833333333333)
        self.assertLess(a["interval_rad"][0], 0.)
        shared = solve(dict(self.case, clock_ids=["one"]*6, clock_jitter_s={"one":.01}))
        self.assertGreater(shared["interval_rad"][0], 0.)
        self.assertEqual(shared["bounds_rad"]["timing"], 0.)
        self.assertAlmostEqual(a["bounds_rad"]["timing"]*1e6, .2)
        self.assertAlmostEqual(a["separate_timing_rad"]*1e6, .8)
        names = list("abcdef")
        b = solve(dict(self.case, clock_ids=names, clock_jitter_s=dict.fromkeys(names, .01)))
        self.assertLess(b["interval_rad"][0], 0.)
        self.assertAlmostEqual(a["indicated_change_rad"]*1e6, 1.5)

    def test_same_exposure(self):
        self.case["shutters"][3:] = self.case["shutters"][:3]
        self.case.update(local_error_m=[0.]*6, bias_change_m=0.)
        out = solve(self.case)
        self.assertEqual(out["kernel_area_s2"], [0., 0.])
        self.assertEqual(out["bounds_rad"]["timing"], 0.)

    def test_sign_changing_cdf(self):
        from fractions import Fraction as F
        from os_physics.monitor_change import _distance
        # Unit uniform minus midpoint mass, then minus endpoint masses.
        self.assertEqual(_distance([(F(0), F(1), F(1)), (F(.5), F(.5), F(-1))]), F(.25))
        self.assertEqual(_distance([(F(0), F(1), F(1)), (F(0), F(0), F(-.25)),
                                    (F(1), F(1), F(-.75))]), F(5, 16))

    def test_invalid(self):
        for kw in (dict(clock_ids=["near"]*6), dict(clock_jitter_s={"near":.13,"far":0}),
                   dict(local_error_m=[1]*3), dict(bias_change_m=-1)):
            with self.assertRaises(ValueError):
                solve(dict(self.case, **kw))
