import unittest
from unittest.mock import patch

from os_physics import examples, holdout


class MotionPlan(unittest.TestCase):
    def test_fixed_fit_and_negative_result(self):
        plan = holdout.freeze_motion(**examples.load("analysis/freeze_motion"))
        evaluation = examples.load("analysis/score_motion")["evaluation"]
        with patch("numpy.linalg.lstsq",side_effect=AssertionError("refit")):
            result = holdout.score_motion(**plan,evaluation=evaluation)
        self.assertEqual(result["specimens"]["c"]["paired"],2)
        self.assertAlmostEqual(result["rmse_m"]*1e6,2.1081851068)
        self.assertGreater(result["rmse_m"],result["zero_rmse_m"])
        plan["record"]["max_gap_s"] = 4
        with self.assertRaisesRegex(ValueError,"digest"):
            holdout.score_motion(**plan,evaluation=evaluation)

    def test_leakage(self):
        for field,label in (("source","synthetic"),("specimen","a")):
            job = examples.load("analysis/freeze_motion")
            job["planned"]["c1"][field] = label
            with self.assertRaisesRegex(ValueError,"training"):
                holdout.freeze_motion(**job)

    def test_incomplete(self):
        job = examples.load("analysis/score_motion")
        job["evaluation"]["c1"]["motion_m"] = [[5,0]]
        self.assertIsNone(holdout.score_motion(**job)["rmse_m"])
        job["evaluation"]["c1"]["specimen"]="elsewhere"
        with self.assertRaisesRegex(ValueError,"identity"):
            holdout.score_motion(**job)
        job["evaluation"].clear()
        with self.assertRaisesRegex(ValueError,"every"):
            holdout.score_motion(**job)
