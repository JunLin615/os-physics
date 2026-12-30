from fractions import Fraction as Q
import json
from pathlib import Path
import unittest
from unittest.mock import patch

from os_physics import solve


def fixture():
    return json.loads((Path(__file__).parents[1]/"examples/pulse_calibration.json").read_text())


class PulseCalibration(unittest.TestCase):
    def test_joint_gain_and_baseline(self):
        data = fixture()
        result = solve(data)["window_fit"]
        self.assertEqual(result["status"], "compatible")
        witness = result["witness"]
        self.assertEqual(witness["gain"], "9/8")
        self.assertEqual(witness["baseline_J"], "-1/16")
        self.assertEqual(sum(map(Q, witness["equal_bin_masses"]))+
                         Q(witness["center_fraction"])+Q(witness["edge_fraction"]), 1)
        for name, ref in data["mode_references"].items():
            t = ref["windows_s"][0][1]
            actual = 9/8*t**2/2-t/16
            self.assertEqual(witness["predictions_J_s"][name], [actual, actual])

        data["window_observations"]["extended"]["value_J_s"] += 1/64
        result = solve(data)["window_fit"]
        self.assertTrue(all(row["overlap"] for row in result["windows"].values()))
        self.assertEqual(result["status"], "excluded")
        self.assertGreater(result["separator"]["gap_lower_J_s"], .007)

    def test_signed_baseline(self):
        data = fixture()
        data["segments"].append(dict(duration_s=1, conductance_W_K=[[0]],
                                     impulses_J=[], offsets_s=[]))
        data["mode_references"] = dict(diff=dict(terms=[dict(weights=[1])],
                                                 windows_s=[[0, .5], [0, .25]],
                                                 window_gains=[1, -2]))
        data["window_calibration"] = dict(gain=[1, 1], baseline_J=[2, 3])
        data["window_observations"] = dict(diff=dict(value_J_s=-.375, error_J_s=0))
        result = solve(data)["window_fit"]
        self.assertEqual(result["witness"]["predictions_J_s"]["diff"], [-.375, -.375])
        data["window_observations"]["diff"]["value_J_s"] = 0
        self.assertEqual(solve(data)["window_fit"]["status"], "excluded")

    def test_narrow_fixed_values(self):
        data = fixture()
        g, b = 1+2**-38, -2**-39
        data["window_calibration"] = dict(gain=[g, g], baseline_J=[b, b])
        for name, ref in data["mode_references"].items():
            t = ref["windows_s"][0][1]
            data["window_observations"][name]["value_J_s"] = g*t**2/2+b*t
        witness = solve(data)["window_fit"]["witness"]
        self.assertEqual(Q(witness["gain"]), Q(g))
        self.assertEqual(Q(witness["baseline_J"]), Q(b))

    def test_unverified_proposal(self):
        with patch("os_physics._pulse_calibration.linprog") as lp:
            lp.return_value.x = [0.]*12
            lp.return_value.success = False
            self.assertEqual(solve(fixture())["window_fit"]["status"], "unresolved")

    def test_input(self):
        data = fixture()
        for item in ({}, dict(gain=[0, 1], baseline_J=[0, 1]),
                     dict(gain=[2, 1], baseline_J=[0, 1]),
                     dict(gain=[1, 1], baseline_J=[0]),
                     dict(gain=[1, 1], baseline_J=[0, True])):
            with self.assertRaises(ValueError):
                solve(dict(data, window_calibration=item))
        del data["window_observations"]
        with self.assertRaises(ValueError):
            solve(data)


class PulseHoldouts(unittest.TestCase):
    def test_shared_scale_and_offset(self):
        data = fixture()
        expected = data["window_observations"].pop("extended")["value_J_s"]
        data["window_holdouts"] = ["extended"]
        for error in (0, 1/1024):
            for row in data["window_observations"].values():
                row["error_J_s"] = error
            fit = solve(data)["window_fit"]
            self.assertNotIn("extended", fit["witness"]["predictions_J_s"])
            result = fit["holdouts"]["extended"]
            # P(.75) = 3/4 P(.5) + 3/8 P(1) for any calibration of
            # the forced uniform pulse. Both error extremes are feasible.
            lo, hi = result["conditional_J_s"]
            self.assertLessEqual(lo, expected-9*error/8)
            self.assertGreaterEqual(hi, expected+9*error/8)
            self.assertLess(hi-lo, 9*error/4+1e-12)
            self.assertLess(hi, expected+1/64)
            self.assertGreater(result["prior_J_s"][1], expected+1/64)

    def test_multiple_signed_targets_with_free_density(self):
        data = fixture()
        data["segments"][0]["max_rate_per_s"] = [4]
        data["window_observations"] = dict(early=dict(value_J_s=.125, error_J_s=0))
        data["mode_references"]["reverse"] = dict(
            data["mode_references"]["early"], window_gains=[-2])
        data["window_holdouts"] = ["reverse", "extended"]
        result = solve(data)["window_fit"]["holdouts"]
        self.assertEqual(result["reverse"]["conditional_J_s"], [-.25, -.25])
        lo, hi = result["extended"]["conditional_J_s"]
        # Uniform density with g=1, B=0 remains possible.
        self.assertLessEqual(lo, 9/32)
        self.assertGreaterEqual(hi, 9/32)

    def test_missing_direction_retains_prior(self):
        data = fixture()
        del data["window_calibration"]
        data["segments"][0]["max_rate_per_s"] = [2]
        data["window_observations"] = dict(early=dict(value_J_s=.125, error_J_s=0))
        data["window_holdouts"] = ["extended"]
        with patch("os_physics._pulse_calibration.linprog") as lp:
            lp.return_value.success = False
            result = solve(data)["window_fit"]["holdouts"]["extended"]
        self.assertEqual(result["conditional_J_s"], result["prior_J_s"])
        self.assertEqual(result["contrast_weights"], {})

    def test_bad_targets_and_excluded_data(self):
        data = fixture()
        del data["window_observations"]["early"]
        for bad in ([], ["whole"], ["missing"], ["early"]*2, "early", [[]]):
            with self.assertRaises(ValueError):
                solve(dict(data, window_holdouts=bad))
        data["window_observations"]["whole"]["value_J_s"] = -10
        fit = solve(dict(data, window_holdouts=["early"]))["window_fit"]
        self.assertEqual(fit["status"], "excluded")
        self.assertNotIn("holdouts", fit)


class HoldoutContrasts(unittest.TestCase):
    def case(self):
        data = fixture()
        data["window_observations"] = dict(early=dict(value_J_s=7/64, error_J_s=1/1024))
        data["window_holdouts"] = ["extended", "whole"]
        data["window_holdout_contrasts"] = dict(check=dict(extended=1, whole=-3/8))
        return data

    def test_joint_prediction_and_inconsistent_pair(self):
        data = self.case()
        fit = solve(data)["window_fit"]
        self.assertEqual(set(fit["witness"]["predictions_J_s"]), {"early"})
        row = fit["holdout_contrasts"]["check"]
        lo, hi = row["conditional_J_s"]
        self.assertLessEqual(lo, 333/4096)
        self.assertGreaterEqual(hi, 339/4096)
        self.assertLess(hi-lo, 6/4096+1e-12)
        # Each future value is separately admissible, using different
        # calibrations at the same exact early reading.
        for name, value in (("extended", .234375), ("whole", .5)):
            low, high = fit["holdouts"][name]["conditional_J_s"]
            self.assertLessEqual(low, value)
            self.assertGreaterEqual(high, value)
        trial = .234375-3/8*.5
        self.assertLess(row["separate_J_s"][0], trial)
        self.assertLess(trial, lo)
        # Independent check by actually fitting all three observations.
        del data["window_holdouts"], data["window_holdout_contrasts"]
        data["window_observations"].update(extended=dict(value_J_s=.234375, error_J_s=0),
                                           whole=dict(value_J_s=.5, error_J_s=0))
        self.assertEqual(solve(data)["window_fit"]["status"], "excluded")

    def test_variable_pulse_signed_exposure(self):
        data = self.case()
        del data["window_calibration"]
        data["segments"][0]["max_rate_per_s"] = [4]
        data["window_observations"]["early"]["value_J_s"] = .125
        data["mode_references"]["extended"]["window_gains"] = [-1]
        fit = solve(data)["window_fit"]
        row = fit["holdout_contrasts"]["check"]
        # Uniform density is feasible.
        lo, hi = row["conditional_J_s"]
        self.assertLessEqual(lo, -9/32-3/16)
        self.assertGreaterEqual(hi, -9/32-3/16)
        self.assertLessEqual(row["separate_J_s"][0], lo)
        self.assertGreaterEqual(row["separate_J_s"][1], hi)

    def test_contrast_inputs(self):
        data = self.case()
        for bad in ([], {}, {"": {}}, {"c": []}, {"c": {"early": 1, "whole": 1}},
                    {"c": {"extended": 0, "whole": 1}}, {"c": {"extended": True, "whole": 1}},
                    {"c": {"extended": 1, "whole": float("nan")}}):
            with self.assertRaises(ValueError):
                solve(dict(data, window_holdout_contrasts=bad))
        del data["window_holdouts"]
        with self.assertRaises(ValueError):
            solve(data)
