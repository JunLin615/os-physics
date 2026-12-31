import json
import unittest

import numpy as np

from os_physics import examples, mesh_contact, solve, solid_pulse
from test_follower_pulse import case


def drive(count, force, loads=()):
    job = case("follower_slip", count)
    options = job.pop("coupled_pulse")
    segment = dict(dt_s=1e-6, loads=[dict(face=["shoe","z-"], force_N=[force,0,0]), *loads])
    options.pop("segments")
    return dict(kind="mesh_contact", mount=job, follower=options, search="follower",
                segments=[segment]*4)


class Tracking(unittest.TestCase):
    def test_edges(self):
        job = drive(1,900)
        job["mount"]["steps"][0]["loads"]["shoe"]["translation_m"][0] = .001665
        result = solve(job)
        rows = result["response"]["steps"]
        c = rows[1]["stops"]
        self.assertEqual(c["partner_changes"],[0,1,4])
        self.assertEqual(c["target"][:2],[None,None])
        self.assertEqual(c["target"][4],[0,0])
        self.assertEqual(c["interval_target"][4],[0,1])
        self.assertGreater(np.linalg.norm(c["shear_Pa"][4]),1e4)
        np.testing.assert_equal(c["shear_Pa"][:2],np.zeros((2,3)))
        self.assertEqual(rows[2]["stops"]["transferred_J"][:2],[0.,0.])
        pulse = result["pulse"]
        steps = pulse.pop("segments")
        first = solid_pulse.solve(**pulse,segments=steps[:2])
        token = json.loads(json.dumps(first["restart"]))
        rest = solid_pulse.solve(**pulse,segments=steps[2:],restart=token)
        self.assertEqual(rest["steps"],rows[2:])
        pulse["preload"]["projection"]["pairs"][0]["search_m"] *= 2
        with self.assertRaisesRegex(ValueError,"restart"):
            solid_pulse.solve(**pulse,segments=steps[2:],restart=token)

    def test_arrival(self):
        job = drive(1,-900)
        job["mount"]["steps"][0]["loads"]["shoe"]["translation_m"][0] = .001668
        result = solve(job)
        steps = result["response"]["steps"]
        self.assertIn(None,steps[0]["entry_stops"]["target"])
        self.assertNotIn(None,steps[-1]["stops"]["target"])
        self.assertGreater(min(steps[-1]["stops"]["conductance_W_K"]),0.)

    def test_competing(self):
        # Superposed alternative skins for a discrete partner switch test.
        job = drive(2,500,[dict(face=["right","z+"], force_N=[0,0,2000])])
        job["mount"]["steps"][1]["loads"]["right"] = dict(translation_m=[-.02,0,-3e-6])
        job["mount"]["pairs"][1]["friction"]["heat_to_source"] = .8
        result = solve(job)
        rows = result["response"]["steps"]
        left,right = [i["history"] for i in result["interfaces"]]
        self.assertEqual(right[1]["endpoint"]["sample_indices"],[])
        self.assertEqual(left[1]["interval"]["sample_indices"],[])
        np.testing.assert_allclose(rows[1]["stops"]["shear_Pa"],0.,atol=1e-9)
        self.assertEqual(rows[1]["stops"]["interval_share"],[.8]*6)
        self.assertGreater(rows[-1]["slip_J"],1e-7)
        self.assertAlmostEqual(sum(left[-1]["interval"]["a"]["slip_heat_J"])/rows[-1]["slip_J"],.3)
        for step in rows:
            self.assertLess(abs(step["mechanical_residual_J"]),1e-14)
            self.assertLess(abs(step["thermal_residual_J"]),1e-11)
        job.update(events=dict(max_step_s=1e-6,tolerance_s=1e-7,max_substeps=30))
        event = solve(job)["response"]
        self.assertTrue(event["commands"][1]["events"])
        history = event["inertial_observations"]["shoe"]["history"]
        self.assertEqual([h["time_s"] for h in history],[0.]+[s["time_s"] for s in event["steps"]])

    def test_area(self):
        for mode in ("area","swept"):
            job = examples.load("mesh_contact")
            job["mount"]["pairs"][0]["mu"] = 0.
            job.pop("detector")
            job["segments"] = job["segments"][:1]
            job.update(search=mode,layers="front",
                       events=dict(max_step_s=2e-6,tolerance_s=5e-7,max_substeps=20))
            if mode == "swept":
                job["segments"][0].update(sweep_fraction=.5,sweep_curve="partners")
            result = solve(job)
            c = result["response"]["steps"][0]["stops"]
            row = result["interfaces"][0]["history"][0]
            interval = row["interval"]
            np.testing.assert_allclose(np.subtract(interval["a"]["temperature_K"],
                                                   interval["b"]["temperature_K"]) *
                                       c["mean_conductance_W_K"] * 2e-6,
                                       interval["b"]["conducted_in_J"],atol=1e-18)
            self.assertEqual(len(row["endpoint"]["a"]["stress_Pa"]),len(c["pressure_Pa"]))
