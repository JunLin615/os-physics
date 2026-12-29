import unittest

import numpy as np

from benchmarks.feed_logs import study
from os_physics.project import record,replay,run


class FeedLogs(unittest.TestCase):
    def test_integrals(self):
        case = study()
        case["feeds"] = dict(reversed(list(case["feeds"].items())))
        result = run(case,"calorimetry")
        cold = result["feeds"]["cold supply"]
        warm = result["feeds"]["warm supply"]
        np.testing.assert_allclose(cold["mass_kg"],[.0015,.0025])
        np.testing.assert_allclose(warm["mass_kg"],[.0025,.0015])
        np.testing.assert_allclose(cold["coolant_J"],[15.75,26.25])
        np.testing.assert_allclose(warm["predicted_J"],[-28.75,-17.25])
        np.testing.assert_allclose(result["predicted_J"],[-13,9])
        np.testing.assert_allclose(result["sum_absolute_feed_residuals_J"],0,atol=1e-12)
        self.assertAlmostEqual(result["fluid_study"]["predicted_minus_log"]["total_std_J"],0)
        self.assertAlmostEqual(result["fluid_study"]["coolant"]["total_std_J"],.08)

    def test_hidden_bias(self):
        case = study(True)
        result = run(case,"calorimetry")
        np.testing.assert_allclose(result["predicted_minus_log_J"],0,atol=1e-12)
        np.testing.assert_allclose(result["sum_absolute_feed_residuals_J"],[2,2])
        for name,q in [("cold supply",10.5),("warm supply",11.5)]:
            np.testing.assert_allclose(result["feeds"][name]["predicted_minus_log_kg"],-.001/q)
        data = record(case,source="synthetic",revision="test",analysis="calorimetry",
                      readings={"feeds/cold supply/predicted_minus_log_J/1":dict(unit="J",absolute=1e-10)})
        self.assertTrue(replay(data)["within"])

    def test_labels_and_coverage(self):
        case = study()
        with self.assertRaisesRegex(ValueError,"replace"):
            run(dict(case,rate={}),"calorimetry")
        case["feeds"]["wrong"] = case["feeds"].pop("warm supply")
        with self.assertRaisesRegex(ValueError,"unique model"):
            run(case,"calorimetry")
        case.pop("model")
        case.pop("aggregate_model")
        self.assertAlmostEqual(run(case,"calorimetry")["total_J"],-4)
        case["feeds"]["wrong"]["rate"]["max_gap_s"] = .2
        with self.assertRaisesRegex(ValueError,"feed wrong.*gap"):
            run(case,"calorimetry")
