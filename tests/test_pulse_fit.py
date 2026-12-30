from fractions import Fraction as Q
import json
from pathlib import Path
import unittest
from unittest.mock import patch

import mpmath

from os_physics import solve


def case():
    return json.loads((Path(__file__).parents[1]/"examples/pulse_windows.json").read_text())


class PulseFit(unittest.TestCase):
    def test_individual_overlap_and_separation(self):
        data = case()
        fit = solve(data)["window_fit"]
        self.assertTrue(all(w["overlap"] for w in fit["windows"].values()))
        self.assertEqual(fit["status"], "excluded")
        sep = fit["separator"]
        self.assertGreater(sep["gap_lower_J_s"], .02)
        self.assertGreater(sep["observed_J_s"][0], sep["model_J_s"][1])
        # A useless floating proposal must not be accepted on trust.
        with patch("os_physics._pulse_fit._direction", return_value={"early": 1., "extended": 0.}):
            self.assertEqual(solve(data)["window_fit"]["status"], "unresolved")
        for row in data["window_observations"].values():
            row["error_J_s"] = 1/16
        relaxed = solve(data)["window_fit"]
        self.assertEqual(relaxed["status"], "compatible")
        self.assertEqual(relaxed["witness"]["center_fraction"], "1")

    def test_uniform_witness_and_unresolved(self):
        data = case()
        data["mode_references"]["short"] = dict(terms=[dict(weights=[1])], windows_s=[[0, .125]])
        for name, value in zip(("early", "extended", "short"), (1/8, 9/32, 1/128)):
            data["window_observations"][name] = dict(value_J_s=value, error_J_s=0)
        fit = solve(data)["window_fit"]
        self.assertEqual(fit["witness"]["center_fraction"], "1/2")
        self.assertEqual(fit["witness"]["predictions_J_s"]["short"], [1/128, 1/128])
        data["segments"][0]["max_rate_per_s"] = [4]
        # Uniform density remains feasible but need not be a mixture of
        # the central and outer saturated densities at the new ceiling.
        with patch("os_physics._pulse_fit._histogram", return_value=None):
            self.assertEqual(solve(data)["window_fit"]["status"], "unresolved")
        fit = solve(data)["window_fit"]
        self.assertEqual(fit["status"], "compatible")
        masses = list(map(Q, fit["witness"]["equal_bin_masses"]))
        self.assertEqual(masses, [Q(1, 8)]*8)
        self.assertEqual(sum(masses), 1)
        self.assertEqual(sum(m*(2*j-7) for j, m in enumerate(masses)), 0)
        self.assertTrue(all(0 <= m <= Q(1, 2) for m in masses))
        for name, end in (("early", 4), ("extended", 6), ("short", 1)):
            mean = sum(m*Q(2*(end-j)-1, 16) for j, m in enumerate(masses[:end]))
            self.assertEqual(mean, data["window_observations"][name]["value_J_s"])

    def test_asymmetric_histogram(self):
        data = case()
        data["mode_references"].clear()
        data["window_observations"].clear()
        rates = [2, 0, 0, 2, 1, 1, 1, 1]
        for end in range(1, 9):
            data["mode_references"][str(end)] = dict(terms=[dict(weights=[1])],
                                                       windows_s=[[0, end/8]])
            value = sum(r*(2*(end-j)-1)/128 for j, r in enumerate(rates[:end]))
            data["window_observations"][str(end)] = dict(value_J_s=value, error_J_s=0)
        found = solve(data)["window_fit"]["witness"]["equal_bin_masses"]
        self.assertEqual(list(map(Q, found)), [Q(r, 8) for r in rates])

        # A floating proposal can have perfect mass, moment and rate but
        # fail to reproduce those eight cumulative readings.
        with patch("os_physics._pulse_fit.linprog") as lp:
            lp.return_value.x = [.125]*8
            with patch("os_physics._pulse_fit._direction", return_value=None):
                self.assertEqual(solve(data)["window_fit"]["status"], "unresolved")

    def test_decay_history_and_trial_radius(self):
        ctx = mpmath.mp.clone()
        ctx.dps = 70
        data = case()
        data["segments"][0]["conductance_W_K"] = [[1+1/1024]]
        data["segments"].append(dict(conductance_W_K=[[2]], duration_s=1,
                                     offsets_s=[], impulses_J=[]))
        data["mode_references"]["early"] = dict(terms=[dict(weights=[1], rates_per_s=[1, 2])],
                                                 windows_s=[[0, .5], [.25, .75]],
                                                 window_gains=[1, -1])
        data["mode_references"]["extended"] = dict(weights=[1])
        rate = ctx.mpf(1+1/1024)
        end = (1-ctx.exp(-rate))/rate
        early = (.5-(1-ctx.exp(-rate/2))/rate)/rate
        reading = early-end*(ctx.exp(-.5)-ctx.exp(-1.5))/2
        data["window_observations"] = dict(early=dict(value_J_s=float(reading), error_J_s=.001))
        fit = solve(data)["window_fit"]
        lo, hi = fit["witness"]["predictions_J_s"]["early"]
        self.assertTrue(lo <= reading <= hi)
        self.assertGreater(hi-lo, .00001)
        data["window_observations"]["early"]["error_J_s"] = 0
        self.assertEqual(solve(data)["window_fit"]["status"], "unresolved")

    def test_input(self):
        data = case()
        data["window_observations"]["early"]["value_J_s"] = -1
        report = solve(data)["window_fit"]
        self.assertFalse(report["windows"]["early"]["overlap"])
        self.assertEqual(report["status"], "excluded")
        for bad in ({}, {"other": {}}, {"early": {"value_J_s": 1, "error_J_s": -1}},
                    {"early": {"value_J_s": 1}}):
            with self.assertRaises(ValueError):
                solve(dict(data, window_observations=bad))
        del data["mode_references"]["early"]["windows_s"]
        with self.assertRaises(ValueError):
            solve(data)
        del data["mode_references"]
        with self.assertRaises(ValueError):
            solve(data)
