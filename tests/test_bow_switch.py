"""Installed spring switch under explicit instrument and material inputs."""
import json
from pathlib import Path
import unittest

import numpy as np

from benchmarks.bow_three import compare
from os_physics import solve


class Switch(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/bow_switch.json").read_text())
        self.spec = self.case["switch"]

    def test_independent_patch_assembly(self):
        result = solve(self.case)
        static = self.case.copy()
        del static["switch"]
        data = compare(static, [(1, 4)])
        expected, = data["results"]
        run = result["switch"]
        self.assertEqual(result["bow_rad"], data["before"]["bow_rad"])
        for name in ("coupled", "frozen"):
            self.assertLess(abs(run[name]["initial_rad"]-data["before"]["trial_rad"]), 1e-15)
            self.assertLess(abs(run[name]["final_static_rad"]-data["after"]["trial_rad"]), 1e-15)
            for a, b in zip(run[name]["windows"], expected[name]["windows"], strict=True):
                self.assertLess(abs(a["mean_change_rad"]-b["mean_change_rad"]), 1e-15)
        self.assertGreater(run["feedback_rad"][0], 0)

    def test_no_change(self):
        self.spec["tangent_N_m3"] = self.case["tangent_N_m3"]
        run = solve(self.case)["switch"]
        for row in run["coupled"]["windows"]:
            self.assertEqual(row["mean_change_rad"], 0.)
            self.assertEqual(row["end_deviation_J"], 0.)

    def test_time_scaling(self):
        # Stretch all times by two. Inertia scales by four, damping
        # and heat loss rates halve. The pump scales with velocity.
        del self.case["patches_m"]
        before = solve(self.case)["switch"]
        self.assertLess(before["feedback_rad"][0], 0)
        self.spec["density_kg_m3"] *= 4
        for key in ("mass_per_s", "conductivity_W_m_K", "film_W_m2_K"):
            self.spec[key] /= 2
        self.spec["ends_us"] = [t*2 for t in self.spec["ends_us"]]
        after = solve(self.case)["switch"]
        for a, b in zip(before["coupled"]["windows"], after["coupled"]["windows"], strict=True):
            self.assertAlmostEqual(a["mean_change_rad"], b["mean_change_rad"], delta=1e-15)
            np.testing.assert_allclose(a["end_delta_K"], b["end_delta_K"], rtol=0, atol=1e-10)

    def test_short_exposure(self):
        # Pure tangential switching gives zero vertical acceleration and
        # jerk at rest. The observed displacement starts in fourth order.
        self.spec["ends_us"] = [1e-7]
        early = solve(self.case)["switch"]["coupled"]["windows"][0]
        self.spec["ends_us"] = [2e-7]
        later = solve(self.case)["switch"]["coupled"]["windows"][0]
        self.assertGreater(early["mean_change_rad"], 0.)
        self.assertAlmostEqual(later["mean_change_rad"]/early["mean_change_rad"], 16., delta=1e-5)

    def test_narrow_spacing(self):
        values = []
        for d in (1e-11, 2e-11):
            self.case["patches_m"] = [d, .0002, .0002]
            values.append(solve(self.case)["switch"]["coupled"]["initial_rad"])
        self.assertNotEqual(values[0], 0.)
        self.assertAlmostEqual(values[1]/values[0], 2., delta=1e-11)

    def test_invalid(self):
        self.case["degree"] = 3
        for fields in (dict(ends_us=[0]), dict(ends_us=[1, 1]), dict(thermal_degree=0),
                       dict(lateral_degree=3), dict(tangent_N_m3=[1,-1]), dict(mass_per_s=-1),
                       dict(density_kg_m3=False), dict(typo=True), dict(reference_K=0)):
            with self.assertRaises(ValueError):
                solve(dict(self.case, switch=dict(self.spec, **fields)))
        with self.assertRaises(ValueError):
            solve(dict(self.case, uncertainty={}))
