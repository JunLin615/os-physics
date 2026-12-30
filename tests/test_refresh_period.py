import json
from pathlib import Path
import unittest

from os_physics import solve


class RefreshPeriod(unittest.TestCase):
    def setUp(self):
        path = Path(__file__).resolve().parents[1]/"examples"/"refresh_period.json"
        self.case = json.loads(path.read_text())

    def test_schedules(self):
        row = solve(self.case)
        self.assertEqual(row["exact_sup_s"], "2/5")
        self.assertEqual(row["example_period_s"], "1/3")
        self.assertEqual(row["schedules"]["near"]["skipped_edges"], [1,4])
        self.assertEqual(row["schedules"]["far"]["skipped_edges"], [2,5])

    def test_closed_bins(self):
        data = dict(self.case, channels_K={"probe":[300,300.01,300.03,300.05]})
        self.assertEqual(solve(data)["required_edges"], {"probe":2})
        self.assertIsNone(solve(dict(data, correction_K_s=.05))["exact_sup_s"])
        self.assertEqual(solve(dict(data, error_K=0))["exact_sup_s"], "3/10")

    def test_limits(self):
        with self.assertRaisesRegex(ArithmeticError, "work_limit"):
            solve(dict(self.case, work_limit=1))
        for opts in (dict(interval_s=0), dict(channels_K={"a":[0,1]}), dict(error_K=-.1)):
            with self.assertRaises(ValueError):
                solve(dict(self.case, **opts))
