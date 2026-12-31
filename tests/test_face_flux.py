import unittest

import numpy as np

from os_physics import examples, solve


class FaceFlux(unittest.TestCase):
    def test_reversible_pump(self):
        out = solve(examples.load("thermal-flux"))
        face = out["surface_exchange"]["x+"]
        np.testing.assert_allclose(out["history_K"], [[300], [303], [300]])
        np.testing.assert_allclose(face["interval_end_K"], [[306], [298.5]])
        for step, q, optical in zip(out["intervals"], (300, -300), (250, 0)):
            self.assertEqual(step["stored_J"], q)
            self.assertEqual(step["paths"]["absorbed_J"]["x+"], [optical])
            self.assertEqual(step["paths"]["external_flux_J"]["x+"], [q-optical])
            self.assertEqual(step["paths"]["radiation_J"], [])
            self.assertEqual(step["environment_J"], 0)

    def test_no_artificial_sink(self):
        grid = examples.load("thermal-flux")["grid"]
        del grid["capacity_J_m3K"]
        face = grid["faces"]["x+"]
        del face["external_flux"]
        face["absorption"].update(flux_W_m2=[[50]], total_W=50)
        with self.assertRaisesRegex(ValueError, "unanchored"):
            solve(dict(kind="thermal", grid=grid))
        face.update(h_W_m2K=10, ambient_K=300)
        out = solve(dict(kind="thermal", grid=grid))
        self.assertAlmostEqual(out["temperature_K"][0], 305)
        self.assertAlmostEqual(out["environment_W"][0], 50)

    def test_fan_schedule_and_rear_cooling(self):
        data = examples.load("thermal-flux")
        data["grid"]["faces"]["x+"].update(h_W_m2K=[0, 20], ambient_K=300)
        data["grid"]["faces"]["x-"] = dict(temperature_K=300)
        # Rear conductance 20 W/K. Step 1 stores 150 J. Step 2 has
        # 15 W of initial excess and loses 15 W to the imposed flux.
        out = solve(data)
        np.testing.assert_allclose(out["history_K"], [[300], [301.5], [300]])
        self.assertAlmostEqual(out["surface_exchange"]["x+"]["temperature_K"][0], 299.25)
        self.assertAlmostEqual(out["intervals"][1]["paths"]["convection_J"][1], -150)

    def test_reject_unphysical_extraction(self):
        data = examples.load("thermal-flux")
        data["fixed_K"] = {"0": 300}
        data["grid"]["faces"]["x+"]["external_flux"].update(flux_W_m2=[[-7000]], total_W=-7000)
        with self.assertRaisesRegex(ValueError, "face temperature"):
            solve(data)

    def test_contact_jump_and_reversal(self):
        data = examples.load("thermal-pulse")
        data["grid"].update(k_W_mK=[5, 10], contacts=[[1, 0, .001]])
        data.update(initial_K=[301, 300], extra_power_W=[[0, 10], [20, 0], [0, 0]])
        out = solve(data)
        contact, = out["grid"]["contacts"]
        self.assertEqual(contact["nodes"], [0, 1])
        self.assertAlmostEqual(contact["resistance_K_W"], 10)
        q = np.array(contact["interval_end_W"])
        self.assertLess(q[0], 0)
        self.assertGreater(q[1], 0)
        a, b = np.array(contact["interval_end_face_K"]).T
        np.testing.assert_allclose(a-b, 10*q)
        np.testing.assert_allclose(a+10*q, np.array(out["history_K"])[1:, 0])
        np.testing.assert_allclose(b-5*q, np.array(out["history_K"])[1:, 1])
        self.assertAlmostEqual(contact["jump_K"], a[-1]-b[-1])
