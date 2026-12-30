import json
from pathlib import Path
import unittest
import numpy as np

from os_physics import solve
from os_physics.type_t import emf, temperature


class Terminal(unittest.TestCase):
    def setUp(self):
        self.case = json.loads(
            (
                Path(__file__).resolve().parents[1] / "examples" / "type_t_common.json"
            ).read_text()
        )

    def test_shared(self):
        row = solve(self.case)
        self.assertLess(row["independent_K"][0], 0)
        self.assertGreater(row["shared_K"][0], 0.137)
        self.assertLess(row["shared_K"][1], 0.823)
        for n in ("lower", "upper"):
            self.assertAlmostEqual(
                solve(dict(self.case, panels=8))[n]["interpolation_K"],
                4 * row[n]["interpolation_K"],
            )
        # Fresh standards and queries at fixed reference, all gain and offset corners.
        for r in (24.1, 25.0, 25.9):
            for g in (0.99, 1.01):
                for h in (0.99, 1.01):
                    x = temperature(emf(r) + 502 / g)
                    y = temperature(emf(r) + 518 / h)
                    self.assertGreaterEqual(y - x, row["shared_K"][0])
                    self.assertLessEqual(y - x, row["shared_K"][1])

    def test_breakpoints_against_refits(self):
        self.case["first"]["standards"]["second"] = {
            "hot_C": [49.99, 50.01],
            "reading_uV": [1041, 1045],
        }
        row = solve(self.case)
        a, b = row["shared_reference_C"]
        for r in np.linspace(a, b, 33)[1:-1]:
            bounds = []
            for name in ("first", "second"):
                channel = self.case[name].copy()
                signal = channel.pop("reading_uV")
                result = solve(
                    dict(
                        kind="type_t_calibration",
                        source="fixed refit",
                        reference_C=[float(r)] * 2,
                        queries_uV={"query": signal},
                        **channel,
                    )
                )
                bounds.append(result["queries"]["query"]["hot_C"])
            self.assertGreaterEqual(bounds[1][0] - bounds[0][1], row["shared_K"][0])
            self.assertLessEqual(bounds[1][1] - bounds[0][0], row["shared_K"][1])

    def test_incompatible(self):
        self.case["second"]["standards"]["bath"]["hot_C"] = [28, 29]
        out = solve(self.case)
        self.assertFalse(out["feasible"])
        self.assertIn("separate_reference_C", out)
        self.case["second"]["standards"]["bath"]["hot_C"] = [50, 51]
        self.assertEqual(solve(self.case)["inconsistent_standards"], [None, "bath"])

    def test_fixed(self):
        self.case["reference_C"] = [25, 25]
        out = solve(self.case)
        self.assertEqual(out["shared_K"], out["independent_K"])
        self.assertEqual(out["sections"], 0)
        with self.assertRaises(ValueError):
            solve(dict(self.case, panels=False))
