import unittest

import numpy as np

from benchmarks.tank_initial import case, reference
from os_physics.calorimetry import solve
from os_physics._tank_uncertainty import initial_cases
from os_physics._fluid import Fluid


class TankInitial(unittest.TestCase):
    def test_export(self):
        row = solve(**case())["mass_balance"]["tank"]["attempts"][0]
        study = row["initial_study"]
        self.assertEqual(study["status"],"evaluated")
        for sample in study["samples"]:
            np.testing.assert_allclose(reference(sample),[sample[k]["exported_J"] for k in ("test","total")],
                                       rtol=0,atol=1e-7)
            for key in ("test","total"):
                self.assertAlmostEqual(sample[key]["imbalance_J"],0)
                self.assertEqual(sample[key]["raw_log_J"],row["ledger"][key]["raw_log_J"])
        for key in ("test","total"):
            a,b = study["samples"]
            variation = .25*(a[key]["exported_J"]-b[key]["exported_J"])**2
            conditional = .5*sum(x[key]["joint"]["std_J"][2]**2 for x in (a,b))
            self.assertAlmostEqual(study[key]["std_J"][2]**2,variation+conditional)
            self.assertAlmostEqual(study[key]["initial_covariance_J2"][2][2],variation)
        self.assertEqual(study["test"]["direction"][2],"negative")
        self.assertEqual(study["total"]["direction"][2],"unresolved")

    def test_incomplete(self):
        data = case()
        tank = data["mass_balance"]["tank"]
        tank["wall"]["probe_intervals"] = [0]
        tank["wall"]["wall_intervals"] = [1]
        study = solve(**data)["mass_balance"]["tank"]["attempts"][0]["initial_study"]
        self.assertEqual(study["status"],"incomplete_fits")
        self.assertNotIn("total",study)

    def test_domain(self):
        table = Fluid(**case()["fluid"])
        for sample in [dict(probability=1.,wall_K=333),dict(probability=.4),
                       dict(probability=1.,wrong=300)]:
            with self.assertRaises(ValueError):
                initial_cases(None,table,310,{},source="synthetic",samples=[sample])
