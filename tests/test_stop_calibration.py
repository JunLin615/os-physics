import unittest
from unittest.mock import patch

from benchmarks.stop_calibration import case, displacement
from os_physics import solve


class Calibration(unittest.TestCase):
    def test_known_hardware(self):
        for mismatch in (True, False):
            model = case(2, mismatch)
            model.update(gap_m=[9.e-6]*2, stiffness_N_m3=[1.e11]*2)
            report = solve(model)
            self.assertEqual(report["solves"], 5)
            box, = report["boxes"]
            self.assertEqual(box["status"], "inside")
            lo, hi = box["inside_zero_m"]
            self.assertAlmostEqual(lo, 15.e-9, places=16)
            self.assertAlmostEqual(hi, 25.e-9, places=16)
            hold, = report["holdouts"]
            self.assertEqual(hold["status"], "excluded" if mismatch else "inside")
            for name, result in hold["experiments"].items():
                a, b = result["readings"]["extension"]["predicted_m"]
                self.assertLess(a, displacement(float(name))+20.e-9)
                self.assertGreater(b, displacement(float(name))+20.e-9)

    def test_holdout_never_changes_training(self):
        model = case(2)
        out = solve(model)
        del model["holdouts"]
        self.assertEqual(solve(model)["boxes"], out["boxes"])
        self.assertTrue(any(a <= 1.e11 <= b for a, b in out["possible_stiffness_N_m3"]))
        self.assertTrue(any(a <= 9.e-6 <= b for a, b in out["possible_m"]))
        self.assertTrue(any(a <= 20.e-9 <= b for a, b in out["possible_zero_m"]))
        self.assertTrue(any(row["status"] != "excluded" for row in out["holdouts"]))

    def test_incompatible_zeros(self):
        model = case(0)
        model.update(gap_m=[9.e-6]*2)
        del model["stiffness_N_m3"]
        model["experiments"]["0.08"]["observed_m"]["extension"] = [8.e-6, 8.005e-6]
        self.assertEqual(solve(model)["possible_m"], [])
        for job in model["experiments"].values():
            self.assertTrue(solve(dict(model, experiments={"one": job}))["possible_m"])

    def test_failure_is_not_exclusion(self):
        with patch("os_physics.solid.solve", side_effect=ArithmeticError("failed")):
            out = solve(case(2))
        self.assertEqual(len(out["boxes"]), 4)
        self.assertTrue(all(row["status"] == "unresolved" for row in out["boxes"]+out["holdouts"]))

    def test_inputs(self):
        for change in (dict(zero_m=[1., 0.]), dict(stiffness_N_m3=[0., 1.]),
                       dict(holdouts=case(0)["experiments"])):
            with self.assertRaises(ValueError):
                solve(dict(case(0), **change))
