import unittest

from benchmarks.tank_cadence import minimum, study


class Cadence(unittest.TestCase):
    def test_two_pulses(self):
        row, = study()["rows"]
        # First shift <= -1+.17/.832, second >= -.16/.832.
        self.assertAlmostEqual(row["minimum_period_ppm"], 1e6*(1-.33/.832-.001))
        self.assertAlmostEqual(row["minimum_period_ppm"]*1e-6,
                               max(row["witness"]["total"]["period_excess_s"]))
        self.assertEqual(study(skew_s=.645)["rows"][0]["excluded_by"], ["joint"])

    def test_only_pauses(self):
        data = dict(a=[0.,0.,0.], b=[0.,0.,0.])
        options = dict(delays_s=dict(a=.1, b=.1), resets=[1,2], skew_s=0., reset_s=.03)
        row = minimum(data, **options)
        self.assertEqual(row["minimum_period_ppm"], 0.)
        self.assertGreaterEqual(row["witness"]["a"]["required_s"], .03-1e-10)
        data["a"][1] = 1.
        self.assertEqual(minimum(data, **options)["excluded_by"], ["a"])
        with self.assertRaises(ValueError):
            minimum(dict(a=[0.], b=[0., 1.]), **options)
