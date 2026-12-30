from fractions import Fraction as F
from itertools import product
import unittest

import numpy as np

from benchmarks.fin_held_cover import compare, projection


class HeldCover(unittest.TestCase):
    def test_extreme_shifts(self):
        # Include ticks before the first and after the last timing mark.
        scale, r = F(1001,1000), F(1,1000)
        for losses, spacing in product((0,1,3), (0,100,300000)):
            origin, near, far = projection(98000,losses,spacing,5000,scale,r)
            for i, phase, misses, jitter, sign in product(
                    (1,2), range(0,98001,1000), range(losses+1),
                    (-5000,5000), (-1,1)):
                read = i*spacing+jitter
                k = (read-phase)//98000-misses
                tick = F(phase+98000*k,10**6)
                moved = tick*(scale+sign*r)-scale*origin
                self.assertLessEqual(abs(moved), near if i == 1 else far)

    def test_initial_anchor(self):
        origin, near, far = projection(98000,1,100,5000,1,0)
        self.assertEqual((origin,near,far), (F(-979,10000),F(103,1000),F(1031,10000)))

    def test_cover(self):
        x = np.zeros(4)
        run = (np.array([0.,.2,.4,.6]),x,x)
        mark = dict(end_s=.6, checks_s=[[.6,.6,.6]])
        checks = dict(kind="clock_checks", source="synthetic", scale=[1,1], rate=0,
                      runs=dict(first=mark,second=mark))
        row = compare([run,run],checks,98000,1,100,5000,(1,1),2)
        self.assertAlmostEqual(row["near_K"], .103)
        self.assertAlmostEqual(row["skew_s"], .1131)
        self.assertAlmostEqual(row["far_K"], .1131e-6)
        self.assertEqual(row["omitted_far_times_s"], [[0.,.6]]*2)
        self.assertEqual(row["reference"]["lower_K"], 0.)

    def test_invalid(self):
        for period, losses in [(0,1), (82000,-1), (82000,True)]:
            with self.assertRaises(ValueError):
                projection(period,losses,100,0,1,0)
