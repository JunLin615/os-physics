import json
from pathlib import Path
import unittest
from os_physics import solve
from os_physics.type_t import emf


def row(t, v, width=0.0):
    return dict(hot_C=[t, t], reading_uV=[v - width, v + width])


class Calibration(unittest.TestCase):
    def setUp(self):
        path = (
            Path(__file__).resolve().parents[1] / "examples" / "type_t_calibration.json"
        )
        self.case = json.loads(path.read_text())

    def test_common_calibration(self):
        out = solve(self.case)
        self.assertTrue(all(v["compatible"] for v in out["holdouts"].values()))
        self.assertFalse(out["joint_compatible"])
        self.assertEqual(
            out["queries"], solve(dict(self.case, holdouts=None))["queries"]
        )
        for v in out["vertices"]:
            g, c = v["gain"], v["intercept_uV"]
            self.assertAlmostEqual(
                v["offset_uV"] - g * emf(v["reference_C"]), c, delta=1e-9
            )
            for s in self.case["standards"].values():
                lo, hi = s["reading_uV"]
                self.assertTrue(lo - 1e-9 <= g * emf(s["hot_C"][0]) + c <= hi + 1e-9)

    def test_reference_confounding(self):
        # Known zero reading at 25 C, unknown b. Fitting a common gain
        # and intercept can still give a unique hot temperature.
        out = solve(
            dict(
                self.case,
                gain=[1, 1],
                standards={"point": row(25, 0)},
                queries_uV={"same": [0, 0]},
            )
        )
        self.assertGreater(out["reference_C"][1] - out["reference_C"][0], 2.0)
        for value in out["queries"]["same"]["hot_C"]:
            self.assertAlmostEqual(value, 25.0)

    def test_fixed_points(self):
        # NIST 175 Table 9.3.2 at displayed precision, not instrument measurements.
        x = dict(
            self.case,
            reference_C=[0, 0],
            gain=[1, 1],
            offset_uV=[0, 0],
            standards={
                "a": row(-38.8344, -1434.23, 0.005),
                "b": row(156.5985, 7036.4, 0.05),
            },
            holdouts={
                "c": row(29.7646, 1186.8, 0.05),
                "d": row(321.069, 16095.2, 0.05),
            },
        )
        self.assertTrue(solve(x)["joint_compatible"])
        x["standards"]["extra"] = row(0, 1)
        self.assertEqual(solve(x)["first_inconsistent"], "extra")

    def test_ranges(self):
        x = dict(
            self.case,
            standards={"a": {"hot_C": [20, 30], "reading_uV": [0, 0]}},
            queries_uV={"outside": [1e5, 1e6]},
        )
        out = solve(x)
        self.assertEqual(out["gain"], self.case["gain"])
        self.assertIsNone(out["queries"]["outside"]["hot_C"])
        for opts in [
            dict(gain=[0, 1]),
            dict(reference_C=[401, 402]),
            dict(holdouts={"bath": row(0, 0)}),
            dict(standards={}),
            dict(offset_uV=[1, 0]),
        ]:
            with self.assertRaises(ValueError):
                solve(dict(self.case, **opts))
