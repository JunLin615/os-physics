import unittest

from benchmarks.tank_design import compare, scenarios


class MeterDesign(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.inputs = scenarios()

    def test_windows_and_heat_balance(self):
        existing, active, records = self.inputs
        self.assertEqual(existing, [0, 6, 12, 15])
        self.assertEqual(active, [0, 4, 5, 6, 10, 11, 12])
        self.assertEqual(len(records), 56)
        for r in records:
            self.assertLess(abs(r["balance_error_J"]), 1e-8)
            for k in range(16):
                delta = -.832 if k in r["intervals"] and r["efficiency_drop"] else 0.
                self.assertAlmostEqual(r["total_delta_W"][k], delta)

    def test_paired_design(self):
        # Two unchecked pairs give 2 * (2 singles + 1 double) * 2 laws.
        initial, = compare(*self.inputs, 0)
        self.assertEqual(len(initial["missed"]), 12)
        self.assertAlmostEqual(initial["worst_abs_J"], 1.55094247, places=6)
        rows = compare(*self.inputs, 2)
        self.assertEqual(len(rows), 6)
        self.assertEqual([r["added"] for r in rows[:2]], [[4, 10], [4, 11]])
        self.assertEqual(rows[0]["worst_abs_J"], rows[1]["worst_abs_J"])
        self.assertAlmostEqual(rows[0]["worst_abs_J"], .77311937, places=6)
        self.assertEqual(compare(*self.inputs, 4)[0]["missed"], [])

    def test_insensitive_meter_and_threshold(self):
        row, = compare(*self.inputs, 4, total_only=True)
        self.assertEqual(len(row["missed"]), 28)
        self.assertGreater(row["worst_abs_J"], .43)
        row, = compare(*self.inputs, 4, tolerance_W=1.)
        self.assertEqual(len(row["missed"]), 56)
        for args in [(-1,), (5,), (1, -1.), (1, float("nan"))]:
            with self.assertRaises(ValueError):
                compare(*self.inputs, *args)
