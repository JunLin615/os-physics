from bisect import bisect_right
from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path
import unittest

from os_physics import solve


class Band(unittest.TestCase):
    def setUp(self):
        self.case = json.loads(
            (
                Path(__file__).resolve().parents[1] / "examples" / "refresh_band.json"
            ).read_text()
        )

    def test_change_in_period_required(self):
        result = solve(self.case)
        self.assertTrue(result["feasible"])
        # Differences between the three forced ticks lie in (.09,.11)
        # and (.12,.14). No extra tick can fit with the 100 ms minimum.
        for p in (0.1, 0.105, 0.11, 0.12, 0.13):
            self.assertFalse(
                solve(dict(self.case, min_period_s=p, max_period_s=p))["feasible"]
            )

    def test_grid(self):
        # Propagated interval endpoints are integers, so any feasible
        # chain can be recovered with integer times by rounding up.
        with_gap = [0, 1, 5, 8, 10]
        for low, high in ((1, 2), (2, 2), (3, 4), (4, 5)):
            for seq in product(range(3), repeat=5):
                values = [300 + x for x in seq]
                out = solve(
                    dict(
                        self.case,
                        times_s=with_gap,
                        min_period_s=low,
                        max_period_s=high,
                        channels_K={"a": values},
                        error_K=0.5,
                    )
                )
                states = set(range(-high + 1, 1))
                for t in range(1, 11):
                    nxt = {x for x in states if t - x < high}
                    if any(t - x >= low for x in states):
                        nxt.add(t)
                    states = nxt
                    if t in with_gap:
                        states = {
                            x
                            for x in states
                            if len(
                                {v for u, v in zip(with_gap, values) if x <= u <= t}
                                & {300, 302}
                            )
                            < 2
                        }
                self.assertEqual(out["feasible"], bool(states))
                if states:
                    times = list(map(F, out["refresh_s"]))
                    self.assertTrue(
                        all(low <= b - a <= high for a, b in zip(times, times[1:]))
                    )
                    self.assertTrue(
                        -high < times[0] <= 0 and 10 - high < times[-1] <= 10
                    )
                    k = [bisect_right(times, t) for t in with_gap]
                    for i in range(5):
                        for j in range(i):
                            self.assertTrue(
                                k[i] != k[j] or abs(values[i] - values[j]) <= 1
                            )
                    self.assertEqual(
                        states,
                        {
                            x
                            for x in range(-high, 11)
                            if any(
                                F(a) < x <= F(b)
                                for a, b in out["final_latest_open_closed_s"]
                            )
                        },
                    )

    def test_limits(self):
        with self.assertRaises(ArithmeticError):
            solve(dict(self.case, work_limit=1))
        for opts in [dict(max_period_s=0.01), dict(error_K=-1), dict(channels_K={})]:
            with self.assertRaises(ValueError):
                solve(dict(self.case, **opts))

    def test_maximum_lower_bound(self):
        from benchmarks.fin_refresh_band import ceiling

        # Six different values force five updates over (0,50].
        # Four spacings must fit strictly inside the span.
        row = ceiling(list(range(0, 60, 10)), [[2 * i] for i in range(6)], 20)
        self.assertEqual(row["minimum"], 12)
        self.assertEqual(row["failed_row_one_higher"], 5)
