import unittest
import numpy as np

from os_physics import examples, project, solve


class StageStack(unittest.TestCase):
    def setUp(self):
        self.job = examples.load("stage_stack")

    def test_guide_moments(self):
        # First guide carries 20 N plus 0.2 Nm pitch, second 10 N plus 0.2 Nm.
        # The off-centre upper carriage adds roll to the lower guide only.
        for row in solve(self.job)["positions"]:
            y = row["travel_m"][1]
            s = row["static"]
            roll = -10*y/(20e6*.048**2)
            pitch = .2/(20e6*.064**2) + .2/(12e6*.04**2)
            np.testing.assert_allclose(s["sight_rotation_rad"], [roll, 0, 0], atol=1e-18)
            z = -20/20e6 - 10/12e6 - .04*pitch + y*roll
            self.assertAlmostEqual(s["displacement_m"]["tip"][2], z, places=16)
            for name, force in (("X", 20), ("Y", 10)):
                forces = [r["force_on_child_N"] for r in s["pads"][name].values()]
                np.testing.assert_allclose(np.sum(forces, axis=0), [0, 0, force], atol=1e-13)
            np.testing.assert_allclose(s["residual_N_Nm"], 0, atol=1e-13)

    def test_fixed_rail(self):
        for pad in self.job["stages"][0]["pads"].values():
            pad["rides"] = "parent"
        home, moved, _ = solve(self.job)["positions"]
        self.assertEqual(home["static"]["pads"]["X"]["0"]["point_m"],
                         moved["static"]["pads"]["X"]["0"]["point_m"])
        pitch = moved["static"]["pose_m_rad"][0][4]
        self.assertAlmostEqual(pitch, (.2+20*.02)/(20e6*.064**2), places=16)

    def test_rigid_shift_and_replay(self):
        self.job["travel_m"] = [[0, 0], [.03, 0]]
        a, b = solve(self.job)["positions"]
        np.testing.assert_allclose(a["natural_Hz"], b["natural_Hz"])
        np.testing.assert_allclose(a["static"]["pose_m_rad"], b["static"]["pose_m_rad"], atol=1e-17)
        record = project.record(self.job, source="synthetic", revision="test",
                                readings={"positions/1/static/displacement_m/tip/2":
                                          dict(unit="m", absolute=1e-14)})
        self.assertTrue(project.replay(record)["within"])

    def test_unrestrained(self):
        for pad in self.job["stages"][1]["pads"].values():
            pad["stiffness_N_m"] = [0, 0, 1e7]
        with self.assertRaisesRegex(ValueError, "underconstrained guide on Y"):
            solve(self.job)

    def test_moving_sight(self):
        self.job["sight"] = ["base", "tip"]
        self.job["probes"]["tip"]["point_m"] = [0, -.025, .03]
        with self.assertRaisesRegex(ValueError, "coincident"):
            solve(self.job)


class OpticalTable(unittest.TestCase):
    def setUp(self):
        self.job = examples.load("optical_table")

    def test_roll_and_heave(self):
        # Put horizontal supports at COM level to decouple pitch.
        for pad in self.job["stages"][0]["pads"].values():
            pad["point_m"][2] = 0.
        for result in solve(self.job)["positions"][0]["harmonic"]:
            w = 2*np.pi*result["frequency_Hz"]
            z = 30000 + 1j*w*250
            pitch = 1e-6*(1-1j)*z/(z-20*w*w)
            heave = 2e-6*(1+1j)*z/(4*z-120*w*w)
            for part in ("real", "imag"):
                obs = result[part]
                self.assertAlmostEqual(obs["sight_rotation_rad"][1], getattr(pitch, part), places=16)
                self.assertAlmostEqual(obs["pose_m_rad"][0][2], getattr(heave, part), places=16)
            self.assertAlmostEqual(result["imbalance_W"], 0, places=16)

    def test_stack_with_force(self):
        stack = examples.load("stage_stack")
        stack["harmonic"] = [dict(frequency_Hz=330, floor_m={str(i): [[0]*3]*2 for i in range(4)},
                                  forces=[dict(stage="Y", point_m=[.04, 0, .06],
                                               force_N=[[0, 0, 1], [1, 0, 0]])])]
        for row in solve(stack)["positions"]:
            h = row["harmonic"][0]
            self.assertGreater(h["loss_W"], 0)
            self.assertAlmostEqual(h["input_W"], h["loss_W"], places=14)
            self.assertAlmostEqual(h["loss_W"], sum(p["loss_W"] for pads in h["pads"].values()
                                                     for p in pads.values()))

    def test_missing_floor(self):
        del self.job["harmonic"][0]["floor_m"]["SW"]
        with self.assertRaisesRegex(ValueError, "floor_m"):
            solve(self.job)

    def test_undamped_resonance(self):
        for pad in self.job["stages"][0]["pads"].values():
            del pad["damping_Ns_m"]
        self.job["harmonic"][0]["frequency_Hz"] = np.sqrt(120000/120)/(2*np.pi)
        with self.assertRaisesRegex(ValueError, "resonance"):
            solve(self.job)
