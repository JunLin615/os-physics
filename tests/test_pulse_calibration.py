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
