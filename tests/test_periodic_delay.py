import unittest

import numpy as np

from benchmarks.periodic_delay import case
from os_physics.calorimetry import solve


class PeriodicDelay(unittest.TestCase):
    def test_validate(self):
        result = solve(**case())["mass_balance"]["fit"]
        self.assertEqual(result["training"]["indices"],[0,1])
        self.assertEqual(result["validated"]["indices"],[0])
        first,last = result["attempts"]
        np.testing.assert_allclose(first["offsets_s"],[.04,-.06])
        np.testing.assert_allclose(last["offsets_s"],[4.04,-.06])
        # Each feed integrates 24 grams, plus 3 grams from the triangular pulse.
        h = 1000*10.2+5*10.2**2
        self.assertAlmostEqual(sum(first["adjusted_coolant_J"]),.051*h-.024*22000)
        self.assertAlmostEqual(sum(last["adjusted_coolant_J"]),.048*h-.024*22000)
        self.assertAlmostEqual(last["holdout_rmse_kg"],.0015/np.sqrt(2))
        self.assertEqual(result["training"]["direction"][-1],"unresolved")
        self.assertEqual(result["validated"]["direction"][-1],"positive")

    def test_periodic(self):
        data = case(False)
        fit = solve(**data)["mass_balance"]["fit"]
        self.assertEqual(fit["validated"]["indices"],[0,1])
        self.assertEqual(fit["validated"]["direction"][-1],"negative")
        data["mass_balance"]["fit"]["search"]["sigma_multiplier"] = 4
        fit = solve(**data)["mass_balance"]["fit"]
        self.assertEqual(fit["validated"]["direction"][-1],"unresolved")

    def test_none(self):
        data = case()
        audit = data["mass_balance"]
        audit["outlet_rate"]["csv_text"] = audit["outlet_rate"]["csv_text"].replace("12,4","12,5")
        fit = solve(**data)["mass_balance"]["fit"]
        self.assertEqual(fit["validated"],dict(status="no_accepted_start",indices=[]))
        self.assertEqual(len(fit["attempts"]),2)

    def test_scenarios(self):
        data = case()
        data["fluid_study"] = dict(source="test",deadband_J=.001,
                                  samples=[dict(probability=1.,fluid=data["fluid"])])
        study = solve(**data)["fluid_study"]
        self.assertEqual(study["adjustment_status"],"multiple_starts")
        self.assertNotIn("adjusted_direction",study)
        self.assertEqual(study["samples"][0]["search"]["validated"]["indices"],[0])

    def test_domain(self):
        data = case()
        fit = data["mass_balance"]["fit"]
        fit["search"]["offset_starts_s"][1]["cold supply"] = 5
        with self.assertRaisesRegex(ValueError,"start 1"):
            solve(**data)
        fit["holdout"] = []
        with self.assertRaisesRegex(ValueError,"holdout"):
            solve(**data)
