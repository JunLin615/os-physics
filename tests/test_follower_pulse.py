import json
import unittest

import numpy as np

from os_physics import examples, follower_solid, mesh_contact, solid_pulse


def case(sample="follower_solid", count=2):
    job = examples.load("analysis/"+sample)
    job["steps"] = job["steps"][:count]
    job["coupled_pulse"] = dict(
        rho_kg_m3={name:2700 for name in job["bodies"]},
        observations=dict(shoe=dict(face=["shoe","z-"], datum=["left","z-"])),
        segments=[dict(dt_s=1e-6), dict(dt_s=1e-6, loads=[
            dict(face=["shoe","z-"], force_N=[100.,0.,0.])])])
    return job


class Handoff(unittest.TestCase):
    def test_partner(self):
        j = case()
        result = follower_solid.solve(**j)
        pulse = json.loads(json.dumps(result["pulse"]))
        response = solid_pulse.solve(**pulse)
        row = result["history"][-1]
        first = response["steps"][0]
        self.assertEqual(set(first["stops"]["patch"]), {1})
        np.testing.assert_allclose(first["relative_m"], 0., atol=1e-16)
        self.assertEqual(len(first["relative_m"]), 24)
        self.assertEqual(pulse["preload"]["stress_Pa"][:6], row["bodies"]["left"]["stress_Pa"])
        sites = row["contact"]["samples"]
        np.testing.assert_allclose(first["entry_stops"]["pressure_Pa"], [s["pressure_Pa"] for s in sites])
        face = response["inertial_observations"]["shoe"]
        x = np.add(face["points_m"], face["history"][0]["displacement_m"])
        np.testing.assert_allclose(x, np.asarray(row["bodies"]["shoe"]["current_m"])[np.array(face["nodes"])-16])
        trace, = mesh_contact.traces(pulse, j["pairs"], response)
        self.assertEqual(trace["target"], "right")
        self.assertGreater(sum(trace["history"][0]["a"]["conducted_in_J"]), 0.)

    def test_slip(self):
        j = case("follower_slip")
        result = follower_solid.solve(**j)
        pulse = result["pulse"]
        response = solid_pulse.solve(**pulse)
        first, second = response["steps"]
        self.assertGreater(second["slip_J"], 1e-8)
        self.assertAlmostEqual(sum(second["deposited_J"][16:])/second["slip_J"], .3)
        trace, = mesh_contact.traces(pulse, j["pairs"], response)
        self.assertAlmostEqual(sum(trace["history"][1]["b"]["slip_heat_J"])/second["slip_J"], .7)
        self.assertLess(abs(second["mechanical_residual_J"]), 1e-14)
        steps = pulse.pop("segments")
        a = solid_pulse.solve(**pulse, segments=steps[:1])
        b = solid_pulse.solve(**pulse, segments=steps[1:], restart=a["restart"])
        self.assertEqual(b["steps"][0], second)

    def test_open(self):
        pulse = follower_solid.solve(**case(count=3))["pulse"]
        first = solid_pulse.solve(**pulse)["steps"][0]
        self.assertEqual(sum(first["stops"]["conductance_W_K"]), 0.)
        self.assertEqual(sum(first["stops"]["transferred_J"]), 0.)
        pulse["stops"] = {}
        with self.assertRaisesRegex(ValueError, "projection|preload_faces"):
            solid_pulse.solve(**pulse)

    def test_off_seat(self):
        j = case(count=1)
        j["steps"][0]["loads"]["shoe"]["translation_m"][0] = .01
        with self.assertRaisesRegex(ValueError, "mapped"):
            follower_solid.solve(**j)
