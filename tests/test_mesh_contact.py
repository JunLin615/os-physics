import json
import unittest

import numpy as np

from os_physics import examples, follower_solid, gmsh, solve, solid_pulse


class Contact(unittest.TestCase):
    def test_open_and_close(self):
        result = examples.solve("mesh_contact")
        steps = result["response"]["steps"]
        joint, = result["interfaces"]
        for row, step in zip(joint["history"], steps):
            a, b = row["a"], row["b"]
            np.testing.assert_allclose(a["conducted_in_J"], -np.array(b["conducted_in_J"]))
            np.testing.assert_allclose(a["traction_Pa"], -np.array(b["traction_Pa"]))
            np.testing.assert_allclose(np.subtract(a["temperature_K"], b["temperature_K"]) *
                                       step["stops"]["mean_conductance_W_K"] * 2e-6,
                                       b["conducted_in_J"], atol=1e-19)
            self.assertAlmostEqual(sum(step["deposited_J"]), 2*sum(a["slip_heat_J"]), places=14)
            self.assertLess(abs(step["thermal_residual_J"]), 1e-12)
            self.assertLess(abs(step["mechanical_residual_J"]), 1e-14)
            self.assertGreater(step["bath_out_J"][0], 0.)
            np.testing.assert_allclose(np.subtract(a["inertial_m"], a["relative_m"]),
                                       np.tile([0, 0, 50*step["time_s"]**2],
                                               (len(row["gap_m"]), 1)), atol=1e-19)
        self.assertGreater(min(joint["history"][0]["pressure_Pa"]), 0.)
        self.assertEqual(max(joint["history"][3]["pressure_Pa"]), 0.)
        self.assertGreater(sum(row["slip_J"]), 0.)
        self.assertGreater(max(row["pressure_Pa"]), 0.)
        self.assertTrue(result["detector"]["exposures"][0]["detected"])
        self.assertEqual(steps[0]["input_J"], 4e-6)
        self.assertEqual(len(result["response"]["inertial_observations"]["optic"]["history"]), 7)

    def test_insulated_restart(self):
        job = examples.load("mesh_contact")
        job.pop("detector")
        job["mount"]["pairs"][0]["background_W_m2K"] = 0.
        result = solve(job)
        steps = result["response"]["steps"]
        self.assertEqual(sum(steps[3]["stops"]["transferred_J"]), 0.)
        pulse = result["pulse"]
        segments = pulse.pop("segments")
        first = solid_pulse.solve(**pulse, segments=segments[:3])
        restart = json.loads(json.dumps(first["restart"]))
        last = solve(dict(job, restart=restart, segments=job["segments"][3:]))
        self.assertEqual(last["response"]["steps"], steps[3:])
        self.assertEqual(last["interfaces"][0]["history"], result["interfaces"][0]["history"][3:])
        pulse["thermal"]["baths"][0]["temperature_K"] += 1
        with self.assertRaisesRegex(ValueError, "restart"):
            solid_pulse.solve(**pulse, segments=segments, restart=restart)

    def test_nonmatching_equilibrium(self):
        job = examples.load("mesh_contact")
        job.pop("detector")
        m = job["mount"]
        cold = examples.load("workflow/hot_readout")["inputs"]["mount"]["bodies"]["cold"]["mesh"]
        cold["text"] = gmsh.refine(**cold, frame=m["frame"])["text"]
        m["bodies"]["cold"]["mesh"] = cold
        m.pop("baths")
        m["thermal"]["initial_K"]["hot"] = 300
        m["stages"][0].pop("heaters")
        for dt in (1e-6, 2e-6):
            result = solve(dict(job, sparse_modes=2, segments=[dict(dt_s=dt)]*2))
            step = result["response"]["steps"][-1]
            self.assertEqual(len(step["relative_m"]), 35)
            np.testing.assert_allclose(step["relative_m"], 0., atol=1e-17)
            np.testing.assert_allclose(step["temperature_K"], 300., atol=1e-10, rtol=0)
            np.testing.assert_allclose(step["stops"]["pressure_Pa"],
                                       result["pulse"]["preload"]["pressure_Pa"], atol=1e-6)

    def test_follower_mesh(self):
        job = examples.load("analysis/follower_solid")
        job["steps"] = job["steps"][:1]
        expected = follower_solid.solve(**job)
        for body in job["geometry"]["bodies"].values():
            data = gmsh.read(**body["mesh"])
            body["mesh"] = {k:data[k] for k in ("frame","nodes_m","tetrahedra","faces","cell_regions")}
        self.assertEqual(follower_solid.solve(**job)["history"], expected["history"])
