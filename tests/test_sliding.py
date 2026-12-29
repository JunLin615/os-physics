import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve


class Sliding(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/sliding.json").read_text())

    def test_stretch_and_return(self):
        first, last = solve(self.case)["history"]
        self.assertEqual(first["segments"][1], [0, 1, 2])
        # B velocity at x is 1 + (x-t)/(3+t) in mm per unit stroke.
        travel = np.log(4/3)*np.array([20., 22.])*1e-3
        for row, dt, unload in [(first, 1, .0005), (last, 2, .001)]:
            np.testing.assert_allclose(row["slip_m"], travel-unload)
            self.assertAlmostEqual(sum(row["reaction_a_N"]+row["reaction_b_N"]), 0)
            self.assertAlmostEqual(row["stored_J"], .000375)
            self.assertAlmostEqual(row["imbalance_J"], 0, places=14)
            for field, fraction in [("heat_a_W", .3), ("heat_b_W", .7)]:
                self.assertAlmostEqual(dt*sum(row[field]), fraction*row["dissipated_J"])

    def test_refine_and_translate(self):
        first = solve(self.case)["history"][0]
        self.case["times_s"] = [0, .5, 1]
        for key in ("a_m", "b_m"):
            x, y = np.array(self.case[key][:2])
            self.case[key] = [x.tolist(), ((x+y)/2+.001).tolist(), (y+.002).tolist()]
        a, b = solve(self.case)["history"]
        for key in ("heat_a_W", "heat_b_W"):
            np.testing.assert_allclose(first[key], (np.array(a[key])+b[key])/2)
        self.assertAlmostEqual(a["dissipated_J"]+b["dissipated_J"], first["dissipated_J"])

    def test_material_lock(self):
        self.case["a_m"] = [row[1:3] for row in self.case["b_m"]]
        for row in solve(self.case)["history"]:
            self.assertEqual(row["dissipated_J"], 0)
            self.assertAlmostEqual(row["stored_J"], 0)

    def test_missing_coverage(self):
        self.case["a_m"][1][1] = .014
        with self.assertRaisesRegex(ValueError, "cover"):
            solve(self.case)

    def test_two_body_storage(self):
        self.case["times_s"] = [5, 6, 8]
        self.case["network"] = dict(power_W=[0]*6, initial_K=[300]*6,
                                    capacity_J_K=[.01]*6, links=[[0, 1, .02], [3, 4, .01]])
        r = solve(self.case)
        self.assertEqual(r["thermal"]["origin_s"], 5)
        self.assertEqual(r["thermal"]["times_s"], [0, 1, 3])
        total = sum(row["dissipated_J"] for row in r["history"])
        rise = np.array(r["thermal"]["temperature_K"])-300
        self.assertAlmostEqual(.01*sum(rise[:2]), .3*total)
        self.assertAlmostEqual(.01*sum(rise[2:]), .7*total)
        self.case["network"]["times_s"] = [0, 1, 3]
        with self.assertRaisesRegex(ValueError, "sliding supplies"):
            solve(self.case)
