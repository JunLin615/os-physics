import unittest

import numpy as np

from os_physics import examples, project, etalon, hot_etalon


class HeatedLayers(unittest.TestCase):
    def setUp(self):
        self.case = examples.load("analysis/hot_etalon")

    def test_adiabatic(self):
        # All layers heat one isolated node. Constant indices keep the
        # independently computed cold optical absorptance unchanged.
        job = self.case
        packet = etalon.solve(**job["optics"])
        job.update(network=dict(initial_K=[300],capacity_J_K=[.001]),
                   coupling=[dict(node=0)]*3)
        job["steps"][1]["power_factor"] = 2.
        result = hot_etalon.solve(**job)
        for row,t in zip(result["steps"],[.01,.03,.04,.04]):
            self.assertAlmostEqual(row["temperature_K"][0],300+t*packet["absorbed_W"]/.001)
        self.assertAlmostEqual(result["absorbed_J"],.04*packet["absorbed_W"])

    def test_energy(self):
        result = hot_etalon.solve(**self.case)
        self.assertGreater(result["steps"][2]["absorbed_W"],result["steps"][0]["absorbed_W"])
        rejected = 0.
        for row,step in zip(result["steps"],self.case["steps"]):
            T = np.array(row["temperature_K"])
            rejected += (T[2]-300)*.0005*step["dt_s"]
            self.assertAlmostEqual(row["absorbed_W"],sum(row["layer_W"]),places=16)
            self.assertLess(abs(row["imbalance_W"]),1e-15)
            self.assertLess(abs(row["film"]["moment_N"]),1e-16)
            self.assertLessEqual(row["mismatch_K"],self.case["tolerance_K"])
        self.assertAlmostEqual((T-300)@self.case["network"]["capacity_J_K"]+rejected,
                               result["absorbed_J"],places=13)
        self.assertEqual(row["incident_W"],0.)
        self.assertLess(T[0],result["steps"][2]["temperature_K"][0])
        with self.assertRaisesRegex(ValueError,"unresolved"):
            hot_etalon.solve(**dict(self.case,max_iterations=1))
        rec = project.record(self.case,analysis="hot_etalon",revision="local",source="synthetic",
            readings={"steps/2/film/sag_m":dict(unit="m",absolute=0)})
        self.assertTrue(project.replay(rec)["within"])

    def test_subdivision(self):
        # Two equal-index slices share one temperature. Integrating both
        # standing waves separately should leave total absorption unchanged.
        split = examples.load("analysis/hot_etalon")
        a = split["optics"]["layers"][0]
        a["thickness_m"] /= 2
        for rows in (split["optics"]["layers"],split["coupling"],split["laminate"]["layers"]):
            rows.insert(0,rows[0].copy())
        for a,b in zip(hot_etalon.solve(**self.case)["steps"],hot_etalon.solve(**split)["steps"]):
            self.assertAlmostEqual(a["absorbed_W"],b["absorbed_W"],places=15)
            self.assertAlmostEqual(a["film"]["sag_m"],b["film"]["sag_m"],places=16)
