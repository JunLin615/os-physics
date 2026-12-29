import unittest

from benchmarks.tank_timing import designs, feasible, independent, scenarios


class Jitter(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.existing, _, cls.records = scenarios()

    def test_witness(self):
        # Each check can move to an unchanged neighbour, even with no
        # meter error. At k=5 shift back, at k=6 shift forward.
        record = self.records[32]
        self.assertEqual(record["intervals"], [5,6,10,11])
        settings = dict(delay_s=1., bias_W=0., noise_W=0., tolerance_W=0.)
        for k in range(16):
            shift = {5:-1, 6:1, 10:-1, 11:1}.get(k,0)
            for key in ("total_delta_W", "wall_delta_W"):
                self.assertEqual(record[key][k+shift], 0.)
        self.assertTrue(independent(record, range(16), **settings))
        self.assertFalse(feasible(record, range(16), **settings))

    def test_shared_zero(self):
        row = dict(total_delta_W=[.1,-.1], wall_delta_W=[0,0])
        for k in (0,1):
            self.assertTrue(independent(row, [k], delay_s=0.))
        self.assertFalse(independent(row, [0,1], delay_s=0.))
        self.assertTrue(independent(row, [0,1], delay_s=.1))

    def test_all_checks(self):
        options = dict(delay_s=1., independent_readings=True)
        rows = designs(self.existing, range(16), self.records, budget=4, **options)
        full, = designs(self.existing, range(16), self.records, budget=12, **options)
        self.assertEqual(sum(r["missed"] == full["missed"] for r in rows), 45)
        self.assertEqual(len(full["missed"]), 34)
        self.assertAlmostEqual(full["worst_abs_J"], 2.98082217)
        self.assertEqual(len(full["zero_ranges_W"]), 34)
        self.assertTrue(all(set(full["missed"]) <= set(r["missed"]) for r in rows))
