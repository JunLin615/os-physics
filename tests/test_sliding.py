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

    def test_series_springs_and_reversal(self):
        # 1 kN/m in series with 1 kN/m, 0.5 N cap. Yield at 1 mm command.
        self.case.update(times_s=[0, 1, 2, 3, 4],
                         a_m=[[.001], [.005], [.004], [.003], [.002]],
                         b_m=[[0, .00125, .003, .006]]*5,
                         stiffness_N_m=[1000], normal_N=[2], drive_N_m=[1000])
        rows = solve(self.case)["history"]
        self.assertEqual(rows[0]["segments"], [[0, 1, 2]])
        self.assertEqual(rows[3]["segments"], [[2, 1]])
        np.testing.assert_allclose([x["actual_a_m"][0] for x in rows],
                                   [.0045, .004, .0035, .0025])
        np.testing.assert_allclose([x["reaction_a_N"][0] for x in rows],
                                   [-.5, 0, .5, .5], atol=1e-14)
        np.testing.assert_allclose([x["dissipated_J"] for x in rows],
                                   [.0015, 0, 0, .0005], atol=1e-15)
        for x in rows:
            self.assertAlmostEqual(x["stored_J"], 2*x["drive_stored_J"])
            self.assertAlmostEqual(x["imbalance_J"], 0, places=14)

    def test_compliant_stretched_subdivision(self):
        self.case["drive_N_m"] = [1000, 2000]
        self.case["b_m"][1][1] = .004
        coarse = solve(self.case)["history"]
        self.case["times_s"] = [0, .5, 1, 2, 3]
        for key in ("a_m", "b_m"):
            x, y, z = np.array(self.case[key])
            self.case[key] = np.array([x, (x+y)/2, y, (y+z)/2, z]).tolist()
        fine = solve(self.case)["history"]
        for r, a, b in zip(coarse, fine[::2], fine[1::2]):
            for name in ("reaction_b_N", "actual_a_m"):
                np.testing.assert_allclose(b[name], r[name], atol=1e-14)
            for name in ("heat_a_W", "heat_b_W"):
                np.testing.assert_allclose((np.array(a[name])+b[name])/2, r[name], atol=1e-14)
            self.assertAlmostEqual(r["imbalance_J"], 0, places=14)

    def test_drive_coverage_and_input(self):
        self.case["drive_N_m"] = [0, 1000]
        with self.assertRaisesRegex(ValueError, "drive_N_m"):
            solve(self.case)
        self.case["drive_N_m"] = [1000, 2000]
        self.case["a_m"][1][-1] = .0134  # command can overhang
        solve(self.case)
        self.case["a_m"][1][-1] = .0136
        with self.assertRaisesRegex(ValueError, "cover"):
            solve(self.case)
