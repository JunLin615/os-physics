import unittest

from benchmarks.tank_windows import common_clock, study, witness


class CommonClock(unittest.TestCase):
    def test_opposite_endpoints(self):
        data = dict(a=[1.,0.], b=[0.,1.])
        for series in data.values():
            self.assertIsNotNone(witness(series, 1., 0., 0., 0.))
        # Shared windows must avoid the entire two-second powered interval.
        for gap in (0., 1.99, 2.):
            pair = common_clock(data, 1., 0., 0., gap, resets=dict(a=[],b=[]), jump_W=None)
            if gap < 2.:
                self.assertIsNone(pair)
            else:
                self.assertEqual(pair["a"]["shifts_s"], [-1.,1.])
                self.assertEqual(pair["a"]["shifts_s"], pair["b"]["shifts_s"])

    def test_separate_jumps(self):
        pair = common_clock(dict(a=[.1,.1], b=[-.1,-.09]), 0., .1, 0., 0.,
                            resets=dict(a=[],b=[1]), jump_W=.01)
        self.assertAlmostEqual(pair["a"]["zero_W"], -.1)
        self.assertAlmostEqual(pair["b"]["zeros_W"][0], .1)
        self.assertAlmostEqual(pair["b"]["zeros_W"][1], .09)
        with self.assertRaises(ValueError):
            common_clock({}, 1., 0., 0., 2., resets={}, jump_W=None)

    def test_reset_record(self):
        args = dict(runs=2, indices=[0], total_resets=[1,5,6], wall_resets=[1,5,6],
                    total_delay_s=.8, jump_W=.01, shared_clock=True)
        short = study(**args, wall_delay_s=.15)
        self.assertEqual(short["missed"], [])
        self.assertEqual(short["unresolved"], [])
        row, = study(**args, wall_delay_s=.8)["missed"]
        self.assertAlmostEqual(row["required_s"], 1-.17/.832)
        self.assertEqual(row["total"]["shifts_s"], row["wall"]["shifts_s"])
