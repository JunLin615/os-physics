"""Finite linear spring switches with measured exposure endpoints."""
from functools import partial
import json
from pathlib import Path
import unittest

from benchmarks.bow_ramp import ramp
from benchmarks.bow_three import assembly
from os_physics import solve


class Duration(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/bow_switch.json").read_text())
        self.case["degree"] = 3
        self.spec = self.case["switch"]
        self.spec.update(thermal_degree=2, lateral_degree=2, duration_us=.05,
                         ends_us=[.02, .08, .1])

    def test_independent_rows(self):
        run = solve(self.case)["switch"]
        for key in ("coupled", "frozen"):
            rows = run[key]["windows"]
            expected = ramp(self.case, .05, thermal_degree=2, lateral_degree=2,
                            assembly=partial(assembly, n=1, p=3), feedback=key=="coupled",
                            ends_us=self.spec["ends_us"])
            self.assertNotEqual(rows[0]["work_J"], rows[1]["work_J"])
            self.assertEqual(rows[1]["work_J"], rows[2]["work_J"])
            for actual, ref in zip(rows, expected, strict=True):
                self.assertLess(abs(actual["mean_change_rad"]-ref["mean_change_rad"]), 1e-14)
                self.assertLess(abs(actual["balance_J"]), 1e-13)

    def test_short_switch(self):
        self.spec["duration_us"] = 1e-9
        fast = solve(self.case)["switch"]["coupled"]["windows"]
        self.spec["duration_us"] = 0.
        step = solve(self.case)["switch"]["coupled"]
        for a, b in zip(fast, step["windows"], strict=True):
            self.assertAlmostEqual(a["work_J"], step["switch_work_J"], delta=1e-14)
            self.assertAlmostEqual(a["mean_change_rad"], b["mean_change_rad"], delta=1e-11)

    def test_time_scaling(self):
        self.spec.update(tangent_N_m3=[0., 1e14], mass_per_s=5e5)
        run = solve(self.case)["switch"]["coupled"]["windows"]
        self.spec["density_kg_m3"] *= 4
        for key in ("mass_per_s", "conductivity_W_m_K", "film_W_m2_K"):
            self.spec[key] /= 2
        self.spec["duration_us"] *= 2
        self.spec["ends_us"] = [2*t for t in self.spec["ends_us"]]
        slow = solve(self.case)["switch"]["coupled"]["windows"]
        for a, b in zip(run, slow, strict=True):
            for key in ("mean_change_rad", "work_J", "dissipation_J", "stored_change_J"):
                self.assertAlmostEqual(a[key], b[key], delta=1e-13)
            self.assertLess(abs(b["balance_J"]), 1e-13)

    def test_controls(self):
        for options in (dict(duration_us=False),dict(duration_us=-1),dict(rtol=0),
                        dict(duration_us=0, rtol=1e-8),dict(rtol=1)):
            with self.assertRaises(ValueError):
                solve(dict(self.case, switch=dict(self.spec, **options)))
