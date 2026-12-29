import unittest

from os_physics.polynomial_exposure import temperature_duration
from os_physics.project import record, replay


class TemperatureDuration(unittest.TestCase):
    def test_hidden_and_overlapping(self):
        # 321-16(t-.375)^2 and its time reversal. Intervals
        # (.125,.625) and (.375,.875) overlap for .25 s.
        case = dict(times_s=[0, 1], threshold_K=320,
                    temperature_K=dict(a=[318.75, 314.75], b=[314.75, 318.75]),
                    rates_K_s=dict(b=[20, -12], a=[12, -20]))
        project = record(case, analysis="temperature_duration", revision="test",
                         source="synthetic", readings={"union/duration_s/0": dict(unit="s", absolute=0)})
        self.assertTrue(replay(project)["within"])
        result = project["fields"]
        for row, expected in [(result["union"], .75), (result["channels"]["b"], .5)]:
            lo, hi = row["duration_s"]
            self.assertLessEqual(lo, expected)
            self.assertGreaterEqual(hi, expected)
            self.assertLess(hi-lo, 5e-6)
        case.pop("rates_K_s")
        self.assertEqual(temperature_duration(**case)["union"]["duration_s"], [0., 0.])

    def test_validation(self):
        for rates in (dict(a=[-10, 10]), dict(b=[0, 0]), dict(a=[0])):
            with self.assertRaises(ValueError):
                temperature_duration([0, 1], dict(a=[1, 1]), 2, rates_K_s=rates)
