import unittest
from unittest.mock import patch

from benchmarks.fixture_feedback import study as feedback
from benchmarks.fixture_sampling import study


class Restart(unittest.TestCase):
    def test_same_frozen_step(self):
        result = study(plane=1, layers=1, thermal_layers=2, recouple=True)
        initial, held, sampled, final = result["rows"]
        history = result["restart"]["history"]
        self.assertAlmostEqual(sampled["tilt_nrad"], history[0]["tilt_nrad"], places=7)
        self.assertLess(history[-1]["mismatch_K"], 1e-9)
        self.assertLess(abs(history[-1]["balance_W"]), 1e-10)
        cold = feedback("P1", 1, 2, 1, 2, trilinear=True)
        self.assertAlmostEqual(cold["history"][-1]["tilt_nrad"], final["tilt_nrad"], places=4)
        for key in ("tilt_nrad", "mean_normal_Pa", "std_normal_Pa", "rms_shear_Pa"):
            def value(row):
                return row[key] if key in row else row["path"][key]
            total = sum(step[key] for step in result["changes_from_previous"].values())
            self.assertAlmostEqual(total, value(final)-value(initial))

    def test_incomplete(self):
        def run(*args, **kw):
            if "initial_delta_K" in kw:
                return dict(history=[], unresolved="no convergence")
            return feedback(*args, **kw)
        with patch("benchmarks.fixture_sampling.feedback", run):
            row = study(plane=1, layers=1, thermal_layers=1, layer_factor=1, recouple=True)
        self.assertNotIn("changes_from_previous", row)
        self.assertIn("path", row["rows"][2])
        self.assertEqual(row["rows"][3]["unresolved"], "no convergence")

    def test_seed(self):
        with self.assertRaisesRegex(ValueError, "positive temperature"):
            feedback("P1", initial_delta_K=[0.]*66)
