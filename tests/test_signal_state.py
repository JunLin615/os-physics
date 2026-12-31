from copy import deepcopy
import unittest

from os_physics import ensemble, examples


class SignalState(unittest.TestCase):
    def test_loss_and_missing_are_different(self):
        job = examples.load("analysis/signal_loss")
        result = ensemble.solve(**job)["signals"]
        self.assertEqual(result["evidence_probability"], .8)
        self.assertIsNone(result["samples"][1]["samples/1"]["value"])
        self.assertIsNone(result["channels"]["samples/1"]["posterior"]["mean_given_detection"])
        gate = result["channels"]["exposures/0"]
        self.assertAlmostEqual(gate["posterior"]["detected_probability"], 3/8)
        self.assertAlmostEqual(gate["posterior"]["brier"], (5/8)**2)
        job["signals"]["samples/1"]["observed"] = "missing"
        prior = ensemble.solve(**job)["signals"]
        self.assertEqual(prior["probabilities"], [.2, .3, .5])
        job["signals"]["samples/2"]["observed"] = "lost"
        impossible = ensemble.solve(**job)["signals"]
        self.assertEqual(impossible["status"], "incompatible")
        self.assertIsNone(impossible["probabilities"])

    def test_predicted_recovery_uses_baseline_labels(self):
        job = examples.load("analysis/signal_loss")
        other = deepcopy(job["model"])
        other["spot"]["far"]["responsivity_A_W"] = .7
        job["comparison"] = dict(model=other, criteria={"samples/1/far/current_A":
                                  dict(target=.002, limit=.001, tie=0)})
        report = ensemble.solve(**job)["signals"]["channels"]["samples/1"]
        self.assertAlmostEqual(report["paired"]["recovered_probability"], 1.)
        self.assertAlmostEqual(report["paired"]["dropped_probability"], 0.)
        job["signals"]["samples/1"]["value"] = "far/current_A"
        with self.assertRaisesRegex(ValueError, "null value"):
            ensemble.solve(**job)
