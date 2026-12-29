import unittest
from unittest.mock import patch

from benchmarks.tank_windows import common_clock, paired_clock, study, witness


class MeterPeriod(unittest.TestCase):
    def test_total_pulses(self):
        # With blank readings, the middle zero is at most .08 W. Either
        # pulse must shed 1-.17/.832 s while its neighbour can take .16/.832.
        limit = (1-.33/.832-.001)*1e6
        def solve(ppm):
            return paired_clock(dict(total=[-.832, 0., 0., 0., 0., -.832, 0., 0.],
                                     wall=[0.]*8), dict(total=.8, wall=.15), .1, .08, 2.,
                                resets=dict(total=[1,5,6], wall=[1,5,6]),
                                jump_W=.01, skew_s=.66, period_ppm=ppm, reset_s=.001)
        self.assertIsNone(solve(limit-1))
        row = solve(limit)["total"]
        self.assertAlmostEqual(row["period_excess_s"][0], limit*1e-6)
        self.assertAlmostEqual(row["period_excess_s"][4], limit*1e-6)
        self.assertAlmostEqual(row["required_s"], 1-.17/.832+.001)

    def test_shared_pauses(self):
        settings = dict(resets=dict(a=[1,2], b=[2]), jump_W=None, period_ppm=0., reset_s=.01)
        data = dict(a=[0.]*3, b=[0.]*3)
        rows = common_clock(data, .1, 0., 0., .02, **settings)
        for row in rows.values():
            self.assertEqual(row["reset_pauses_s"], [.01, .01])
            self.assertAlmostEqual(row["required_s"], .01)
        # Separate trigger trains cannot match exactly across a unilateral pause.
        with self.assertRaisesRegex(ValueError, "incompatible"):
            paired_clock(data, dict(a=.1, b=.1), 0., 0., .02, skew_s=0., **settings)

    def test_incompatible_second_meter(self):
        record = dict(total_delta_W=[2.,2.], wall_delta_W=[0.,0.])
        with patch("benchmarks.tank_windows.scenarios", return_value=([], [], [record])):
            with self.assertRaisesRegex(ValueError, "incompatible"):
                study(wall_resets=[1], reset_s=.3, wall_delay_s=.1)

    def test_bounds(self):
        for kw in [dict(period_ppm=-1.), dict(reset_s=float("nan")),
                   dict(resets=[1], reset_s=.3)]:
            with self.assertRaises(ValueError):
                witness([0.,0.], .1, 0., 0., **kw)
        self.assertEqual(witness([1.], 1., 0., 0., period_ppm=0.)["period_excess_s"], [])
