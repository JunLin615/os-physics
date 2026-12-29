import unittest
from unittest.mock import patch

import numpy as np

from benchmarks.tank_design import scenarios
from benchmarks.tank_windows import common_clock, paired_clock, study, witness


class PairedTiming(unittest.TestCase):
    def test_reset_threshold(self):
        data = scenarios(2, indices=[0])
        settings = dict(runs=2, indices=[0], total_delay_s=.8, wall_delay_s=.15,
                        total_resets=[1, 5, 6], wall_resets=[1, 5, 6], jump_W=.01)
        # A 0.832 W pulse admits at most 0.17 W unshifted equivalent.
        required = 1-.17/.832
        skew = required-.15
        with patch("benchmarks.tank_windows.scenarios", return_value=data):
            excluded = study(**settings, skew_s=skew-1e-6)
            self.assertFalse(excluded["unresolved"])
            self.assertFalse(excluded["missed"])
            row, = study(**settings, skew_s=skew)["missed"]
            self.assertAlmostEqual(row["required_s"], required)
            starts = [np.array(row[k]["shifts_s"]) for k in ("total", "wall")]
            self.assertAlmostEqual(max(abs(starts[0]-starts[1])), skew)
            self.assertAlmostEqual(max(abs(starts[1])), .15)
            settings["wall_resets"] = []
            result = study(**settings, skew_s=skew)
            self.assertFalse(result["unresolved"])
            self.assertFalse(result["missed"])

    def test_separate_sign_splits(self):
        signals = dict(a=[1., 0.], b=[0., 1.])
        settings = dict(resets=dict(a=[], b=[]), jump_W=None)
        def solve(skew, gap=0.):
            return paired_clock(signals, dict(b=1., a=1.), 0., 0., gap,
                                skew_s=skew, **settings)
        # Opposite shifts of one second are forced when gaps are forbidden.
        self.assertIsNone(solve(1.99))
        pair = solve(2.)
        for k in signals:
            self.assertEqual(pair[k], witness(signals[k], 1., 0., 0., 0.))
        shared = common_clock(signals, 1., 0., 0., 2., **settings)
        self.assertEqual(solve(0., 2.), shared)

    def test_bad_bounds(self):
        for args in (dict(skew_s=-1.), dict(skew_s=np.nan), dict(skew_s=np.inf),
                     dict(skew_s=.1, shared_clock=True)):
            with self.assertRaises(ValueError):
                study(**args)
