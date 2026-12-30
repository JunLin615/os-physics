import unittest

from benchmarks.fixture_pressure_stopping import compare
from benchmarks.fixture_pressure_time import split
from test_fixture_pressure_time import report


def ramp(n, start, tol):
    data = report(n, 0., 0.)
    data.update(tolerance_N=tol, tolerance_K=1.e-9)
    for key, rows in data["rows"][1]["traces"].items():
        for p in rows:
            p.update(tilt_nrad=start-p["time_s"], tilt_rate_nrad_s=-1.)
    return data


class PressureStopping(unittest.TestCase):
    def test_fixed_clock_and_moving_zero(self):
        first = [ramp(i, .91e-6, 1.e-11) for i in (1, 2)]
        last = [ramp(i, 1.03e-6, 1.e-13) for i in (1, 2)]
        out = compare(*first, *last)
        self.assertNotIn("unresolved", out)
        for row in out["paths"].values():
            self.assertLess(row["zero_shift_s"][0], 1.2e-7)
            self.assertGreater(row["zero_shift_s"][1], 1.2e-7)
            for k in ("minimum_nrad", "maximum_nrad"):
                for v in row["change"][k]:
                    self.assertAlmostEqual(v, 1.2e-7, delta=1.e-15)
        with self.assertRaisesRegex(ValueError, "stopping tolerances"):
            split(first[0], last[1], [.1, .2, .5, 1.])
        last[0]["depth"] += 1
        with self.assertRaisesRegex(ValueError, "only stopping"):
            compare(*first, *last)

    def test_keep_incomplete(self):
        cases = [ramp(i, 2.e-6, 1.e-11) for i in (1, 2, 1, 2)]
        self.assertIn("unresolved", compare(*cases))
        cases[-1]["unresolved"] = "failed"
        self.assertEqual(compare(*cases)["unresolved"][-1], "failed")

    def test_original_change_without_a_crossing(self):
        cases = [ramp(i, .91e-6, 1.e-11) for i in (1, 2, 1, 2)]
        for case, level in zip(cases[::2], (-1., -3.)):
            for point in case["rows"][1]["traces"]["full"]:
                point.update(tilt_nrad=level, tilt_rate_nrad_s=0.)
        out = compare(*cases)
        self.assertNotIn("unresolved", out)
        self.assertEqual(out["original_change"]["maximum_nrad"], [-2.]*2)
        for row in out["paths"].values():
            self.assertEqual(row["change"]["minimum_nrad"], [0.]*2)

    def test_distinct_static_and_dynamic_controls(self):
        cases = [ramp(i, .91e-6, 1.e-11) for i in (1, 2, 1, 2)]
        cases[1]["initial_tolerance_N"] = 1.e-11
        for r in cases[2:]:
            r["dynamic_tolerance_N"] = 1.e-14
        out = compare(*cases)
        self.assertEqual(out["settings"][0], out["settings"][1])
        self.assertEqual(out["settings"][2]["dynamic_tolerance_N"], 1.e-14)
        for key in ("initial_tolerance_N", "dynamic_tolerance_N"):
            bad = dict(cases[1], **{key: 1.e-13})
            with self.assertRaisesRegex(ValueError, "stopping"):
                compare(cases[0], bad, *cases[2:])
