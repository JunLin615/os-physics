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
