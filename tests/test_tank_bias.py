import unittest

import numpy as np

from benchmarks.tank_bias import case
from os_physics.calorimetry import solve
from os_physics._tank_uncertainty import fluid_cases


class TankBias(unittest.TestCase):
    def test_missing_weight(self):
        data = case()
        study = solve(**data)["fluid_study"]
        summary = study["tank_summary"]
        self.assertEqual(summary["status"],"incomplete_fits")
        self.assertEqual(summary["failed_probability"],.25)
        self.assertEqual(summary["fitted_probability"],.75)
        self.assertNotIn("total",summary)
        a,b = [s["tank"]["attempts"][0] for s in study["samples"][:2]]
        self.assertEqual(a["diagnostic"]["active_bounds"],{"capacity_J_K":"lower"})
        self.assertGreater(b["capacity_J_K"],2.)
        self.assertEqual(data,case())

    def test_mixture(self):
        study = solve(**case(1.))["fluid_study"]
        summary = study["tank_summary"]
        self.assertEqual(summary["status"],"evaluated")
        for key in ("test","total"):
            rows = [s["tank"]["attempts"][0]["ledger"][key] for s in study["samples"]]
            means = np.array([[row[k] for k in summary[key]["order"]] for row in rows])
            within = np.mean([row["joint"]["covariance_J2"] for row in rows],axis=0)
            np.testing.assert_allclose(summary[key]["mean_J"],means.mean(axis=0))
            np.testing.assert_allclose(summary[key]["covariance_J2"],within+np.cov(means.T,bias=True))

    def test_startup_and_ambiguity(self):
        states = [dict(probability=.25,status="fitted"),dict(probability=.75,status="unresolved_wall_fit")]
        attempts = [dict(initial_study=dict(samples=states))]
        samples = [dict(tank=dict(attempts=a)) for a in (attempts,[],attempts*2)]
        result = fluid_cases(samples,[.5,.3,.2],{})
        self.assertAlmostEqual(result["fitted_probability"],.125)
        self.assertAlmostEqual(result["failed_probability"],.675)
        self.assertAlmostEqual(result["ambiguous_probability"],.2)

    def test_invalid_shift(self):
        data = case()
        data["fluid_study"]["samples"][0]["wall_shift_K"] = True
        with self.assertRaisesRegex(ValueError,"wall_shift_K"):
            solve(**data)
