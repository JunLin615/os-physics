from itertools import product
import unittest

from benchmarks.fin_fast_clock import scan
from os_physics._refresh_loss import losses


class FastClock(unittest.TestCase):
    def test_every_phase(self):
        times = [-1, 3, 8, 15]
        for values in product(range(3), repeat=len(times)):
            rows = list(zip(values, values[::-1]))
            for period in (3, 7, 11):
                out = scan(times, rows, period, 2)
                self.assertLessEqual(out["feasible_phase_length"], period)
                for tick in range(1, period + 1):
                    slots = [
                        [(t + c * 2 - tick) // period for t in times] for c in range(2)
                    ]
                    bands = [
                        v
                        for v in out["bands"]
                        if v["phase_open_closed"][0] < tick <= v["phase_open_closed"][1]
                    ]
                    try:
                        result = losses(list(zip(*rows)), slots, 0.5)
                    except ArithmeticError:
                        self.assertFalse(bands)
                    else:
                        (value,) = bands
                        self.assertEqual(value["forced"], len(result["forced_ticks"]))
                        self.assertEqual(
                            value["maximum_lost"], result["maximum_lost_count"]
                        )

    def test_forced(self):
        out = scan([0, 10, 20], [[0], [2], [4]], 10, 0)
        self.assertEqual(out["bands"][0]["forced"], 2)
        self.assertEqual(out["bands"][0]["maximum_lost"], 0)

    def test_limits(self):
        with self.assertRaises(ArithmeticError):
            scan([0, 2], [[0], [1]], 4, 0, work_limit=1)
        with self.assertRaises(ValueError):
            scan([0, 2], [[0, 0], [1, 1]], 4, 2)
