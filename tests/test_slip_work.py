import math
import unittest

import numpy as np
from scipy.integrate import quad

from os_physics.slip_work import solve


class Bounds(unittest.TestCase):
    def check(self, s, v, caps, expected, window=(0.,1.), panels=32):
        result = solve(initial_Pa=s, change_Pa=v, cap_Pa=caps, stiffness_Pa_m=2,
                       interval=list(window), panels=panels)
        lo, hi = result["work_range_J_m2"]
        self.assertLessEqual(lo, expected+1e-14)
        self.assertGreaterEqual(hi, expected-1e-14)
        return hi-lo

    def test_collinear(self):
        for s, v, caps, expected in (([0,0], [1,0], [1,1], 0),
                                      ([1,0], [-4,0], [1,1], 1),
                                      ([1,0], [0,0], [2,0], .25),
                                      ([0,0], [3,4], [0,1], 1),
                                      ([0,0], [3,0], [1,4], 0),
                                      ([0,0], [3,0], [3,0], 1.125)):
            self.assertLess(self.check(s, v, caps, expected), 1e-12)

    def test_changing_cap(self):
        # Starts tangent to the trial direction. The radius shrinks,
        # so the rim is active immediately. Integrate z=2 tanh(2 integral 1/c).
        for b in (1., .75, .25, 0.):
            def power(t):
                c = 1+(b-1)*t
                u = math.log(c)/(b-1) if b != 1 else t
                return c*(2*math.tanh(2*u)-(b-1))/2
            expected = quad(power, .25, .75)[0]
            widths = [self.check([0,1], [2,0], [1,b], expected, (.25,.75), n)
                      for n in (1, 16, 128)]
            self.assertLess(widths[-1], .03)
            self.assertTrue(np.all(np.diff(widths)<0))

    def test_unrounded_decisions(self):
        args = dict(initial_Pa=[1,0], change_Pa=[1,0], cap_Pa=[1,1],
                    interval=[0,1], stiffness_Pa_m=2)
        for work, expected in ((.5,"within"), (.5000000000000001,"above"),
                               (.49999999999999994,"below")):
            self.assertEqual(solve(**args, work_J_m2=work)["status"], expected)
        args["initial_Pa"] = [1, 1e-20]
        self.assertEqual(solve(**args)["status"], "outside_initial_disk")
        for kw in (dict(panels=True), dict(interval=[1,0]), dict(cap_Pa=[-1,1])):
            with self.assertRaises(ValueError):
                solve(**dict(args, **kw))

    def test_timing(self):
        case = dict(initial_Pa=[0, 1], change_Pa=[2, 0], cap_Pa=[1, 1],
                    stiffness_Pa_m=2, interval=[.25, .75], timing=True)
        work = quad(lambda t: math.tanh(2*t), .25, .75)[0]
        first = quad(lambda t: t*math.tanh(2*t), .25, .75)[0]
        for panels in (1, 16, 128):
            r = solve(**case, panels=panels)
            for field, value in (("centroid", first/work), ("first_moment_J_m2", first)):
                lo, hi = r[field]
                self.assertLess(lo, value)
                self.assertGreater(hi, value)
        self.assertLess(np.ptp(r["centroid"]), .01)

    def test_timing_extremes(self):
        case = dict(initial_Pa=[0, 0], change_Pa=[3, 4], cap_Pa=[0, 1],
                    stiffness_Pa_m=2, interval=[0, 1], timing=True)
        r = solve(**case)
        for key in ("centroid", "first_moment_J_m2"):
            np.testing.assert_allclose(r[key], [2/3]*2, atol=2e-16, rtol=0)
        case.update(cap_Pa=[1, 1], change_Pa=[2, 0])
        np.testing.assert_allclose(solve(**case)["centroid"], [.75]*2)
        case.update(interval=[0, .4])
        self.assertIsNone(solve(**case)["centroid"])
        with self.assertRaises(ValueError):
            solve(**dict(case, timing=1))

    def test_fixed_mass(self):
        case = dict(initial_Pa=[0, 1], change_Pa=[2, 0], cap_Pa=[1, 1],
                    stiffness_Pa_m=2, interval=[0, 1], timing=True)
        for w in (.25, .5, .75, 1.):
            r = solve(**case, work_J_m2=w)
            self.assertEqual(r["fixed_work_centroid"], [w/2, 1-w/2])
        for w in (0., None, 1.1):
            self.assertNotIn("fixed_work_centroid", solve(**case, work_J_m2=w))
        case.update(initial_Pa=[1, 0])
        self.assertEqual(solve(**case, work_J_m2=1.)["fixed_work_centroid"], [.5, .5])
        self.assertNotIn("fixed_work_centroid", solve(**case, work_J_m2=.99))

    def test_fixed_oblique(self):
        work = quad(lambda t: math.tanh(2*t), .25, .75)[0]
        mean = quad(lambda t: t*math.tanh(2*t), .25, .75)[0]/work
        for panels in (1, 16, 128):
            r = solve(initial_Pa=[0, 1], change_Pa=[2, 0], cap_Pa=[1, 1],
                      stiffness_Pa_m=2, interval=[.25, .75], timing=True,
                      panels=panels, work_J_m2=work)
            a, b = r["fixed_work_centroid"]
            self.assertLess(a, mean)
            self.assertLess(mean, b)
            self.assertLessEqual(r["centroid"][0], a)
            self.assertLessEqual(b, r["centroid"][1])
            self.assertLess(b-a, np.ptp(r["centroid"]))

    def test_interval_meter(self):
        case = dict(initial_Pa=[0, 1], change_Pa=[2, 0], cap_Pa=[1, 1],
                    stiffness_Pa_m=2, interval=[0, 1], timing=True)
        for limits in ([.25, .75], [.25, 1.1], [.25, .25]):
            result = solve(**case, observed_J_m2=limits)
            self.assertEqual(result["status"], "overlap")
            self.assertEqual(result["observed_work_centroid"], [.125, .875])
        for limits in ([0, .5], [.5, .4], [True, .75]):
            with self.assertRaises(ValueError):
                solve(**case, observed_J_m2=limits)
        with self.assertRaises(ValueError):
            solve(**case, work_J_m2=.5, observed_J_m2=[.3, .7])
        case["initial_Pa"] = [1, 0]
        for limits, status in (([.8, .9], "below"), ([1.1, 1.2], "above")):
            result = solve(**case, observed_J_m2=limits)
            self.assertEqual(result["status"], status)
            self.assertNotIn("observed_work_centroid", result)
        self.assertEqual(solve(**case, observed_J_m2=[.8, 1.])["observed_work_centroid"], [.5, .5])

    def test_interval_oblique(self):
        mass = quad(lambda t: math.tanh(2*t), .25, .75)[0]
        mean = quad(lambda t: t*math.tanh(2*t), .25, .75)[0]/mass
        case = dict(initial_Pa=[0, 1], change_Pa=[2, 0], cap_Pa=[1, 1],
                    stiffness_Pa_m=2, interval=[.25, .75], timing=True, panels=16)
        low, high = solve(**case, observed_J_m2=[mass-.001, mass+.001])["observed_work_centroid"]
        self.assertLess(low, mean)
        self.assertGreater(high, mean)
        for value in (mass-.001, mass, mass+.001):
            a, b = solve(**case, work_J_m2=value)["fixed_work_centroid"]
            self.assertLessEqual(low, a)
            self.assertGreaterEqual(high, b)
