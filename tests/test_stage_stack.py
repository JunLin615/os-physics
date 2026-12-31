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


class TablePulse(unittest.TestCase):
    def setUp(self):
        self.job = examples.load("table_pulse")

    def test_undamped_uniform_ramp(self):
        t = np.array([0., .003, .01, .07, .09])
        for pad in self.job["stages"][0]["pads"].values():
            del pad["damping_Ns_m"]
        v = 1e-4
        history = self.job["history"]
        history["times_s"] = t.tolist()
        for key in history["floor_m"]:
            history["floor_m"][key] = [[0, 0, v*x] for x in t]
        w = np.sqrt(120000/120)
        for x, row in zip(t, solve(self.job)["positions"][0]["history"]["samples"]):
            self.assertAlmostEqual(row["pose_m_rad"][0][2], v*(x-np.sin(w*x)/w), places=16)
            self.assertAlmostEqual(row["velocity_m_rad_s"][0][2], v*(1-np.cos(w*x)), places=15)
            np.testing.assert_allclose(row["sight_rotation_rad"], 0, atol=1e-18)

    def test_rejoin_at_corner(self):
        import json

        full = solve(self.job)["positions"][0]["history"]
        original = self.job["history"]

        def segment(s):
            return dict(times_s=original["times_s"][s],
                        floor_m={key: v[s] for key, v in original["floor_m"].items()})

        self.job["history"] = segment(slice(0, 2))
        first = solve(self.job)["positions"][0]["history"]
        self.job["history"] = dict(segment(slice(1, None)),
                                   restart=json.loads(json.dumps(first["restart"])))
        second = solve(self.job)["positions"][0]["history"]
        self.assertEqual(full["samples"], first["samples"][:-1]+second["samples"])
        self.assertEqual(full["restart"], second["restart"])
        self.job["history"]["floor_m"]["SW"][0][2] = 0
        with self.assertRaisesRegex(ValueError, "restart mismatch"):
            solve(self.job)

    def test_changed_stack(self):
        history = self.job["history"]
        history["restart"] = solve(self.job)["positions"][0]["history"]["restart"]
        history["times_s"] = [.16, .17, .18, .19, .20, .21, .22]
        self.job["stages"][0]["mass_kg"] += 1
        with self.assertRaisesRegex(ValueError, "restart mismatch"):
            solve(self.job)


class Payload(unittest.TestCase):
    def test_eccentric_mass(self):
        job = examples.load("stage_stack")
        dead = solve(job)["positions"]
        top = job["stages"][1]
        del top["loads"]
        top["payloads"] = [dict(centre_m=[.04, 0, .06], mass_kg=.5)]
        for a, b in zip(dead, solve(job)["positions"]):
            np.testing.assert_allclose(a["static"]["pose_m_rad"], b["static"]["pose_m_rad"])
            self.assertLess(b["natural_Hz"][0], a["natural_Hz"][0])
            np.testing.assert_allclose(b["combined"][1]["centre_m"],
                                       [.02+b["travel_m"][0], b["travel_m"][1], .0525])

    def test_parallel_axis(self):
        job = examples.load("optical_table")
        table = job["stages"][0]
        table["payloads"] = [dict(mass_kg=10, centre_m=[.3, 0, 0], inertia_kg_m2=[.1, .2, .2])]
        a = solve(job)["positions"][0]
        del table["payloads"]
        table["mass_kg"] = 130
        table["centre_m"] = [3/130, 0, 0]
        parallel = 120*10/130*.3**2
        table["inertia_kg_m2"] = [8.1, 20.2+parallel, 27.2+parallel]
        b = solve(job)["positions"][0]
        np.testing.assert_allclose(a["natural_Hz"], b["natural_Hz"])
        for x, y in zip(a["harmonic"], b["harmonic"]):
            for part in ("real", "imag"):
                np.testing.assert_allclose(x[part]["displacement_m"]["west"],
                                           y[part]["displacement_m"]["west"], atol=1e-17)


class Rail(unittest.TestCase):
    def test_opposite_rails(self):
        for rides, sign in (("parent",-1),("child",1)):
            job = examples.load("stage_stack")
            job["travel_m"] = [[sign*.02,0]]
            stage = job["stages"][0]
            for pad in stage["pads"].values():
                pad.update(rides=rides, rail=dict(length_m=.01,span_m=[-.03,.02]))
            r = solve(job)["positions"][0]
            pad = r["static"]["pads"]["X"]["0"]
            self.assertAlmostEqual(pad["rail"]["fraction"],.5)
            shift = -.0025
            self.assertAlmostEqual(pad["point_m"][0],-.064+shift+(.02 if sign==1 else 0))
            # Moment about the shifted pad group. Half stiffness per pad.
            arm = (0 if sign==1 else -.02)-shift
            self.assertAlmostEqual(r["static"]["pose_m_rad"][0][4],
                                   (.2+20*arm)/(10e6*.064**2),places=15)

    def test_detached_guide(self):
        job = examples.load("stage_stack")
        job["travel_m"] = [[.03,0]]
        pads = job["stages"][0]["pads"]
        pads["0"]["rail"] = dict(length_m=.01,span_m=[-.02,.02])
        pad = solve(job)["positions"][0]["static"]["pads"]["X"]["0"]
        self.assertEqual(pad["rail"]["fraction"],0.)
        self.assertEqual(pad["force_on_child_N"],[0.,0.,0.])
        for p in pads.values():
            p["rail"] = pads["0"]["rail"]
        with self.assertRaisesRegex(ValueError,"underconstrained"):
            solve(job)


class DampingHeat(unittest.TestCase):
    def test_partition_and_rejection(self):
        result = examples.solve("workflow/table_heat")["steps"]
        h = result["drive"]["fields"]["positions"][0]["harmonic"][0]
        slab = result["heat"]["fields"]
        for key, pad in h["pads"]["table"].items():
            self.assertAlmostEqual(sum(pad["axis_loss_W"]),pad["loss_W"],places=15)
            self.assertAlmostEqual(pad["child_W"]+pad["parent_W"],pad["loss_W"],places=15)
            self.assertAlmostEqual(pad["child_W"],result["heat"]["case"]["thermal"]
                                   ["additional_sources"][key]["surface_flux"]["power_W"])
            np.testing.assert_allclose(slab["anchors"][key]["centroid_m"],
                result["drive"]["case"]["stages"][0]["pads"][key]["point_m"],atol=1e-14)
        mean = slab["anchors"]["top"]["mean_temperature_K"]
        self.assertAlmostEqual(mean,300+.6*h["input_W"]/(10*.96),places=9)
        self.assertAlmostEqual(slab["fields"]["thermal_baths"][0]["heat_W"],.6*h["input_W"],places=9)

    def test_split_range(self):
        job = examples.load("optical_table")
        job["stages"][0]["pads"]["SW"]["child_fraction"] = 1.1
        with self.assertRaisesRegex(ValueError,"child_fraction"):
            solve(job)


class DrivenGuide(unittest.TestCase):
    def test_acceleration_and_opening(self):
        rows = solve(examples.load("stage_drive"))["positions"]
        for row, a in zip(rows, [0, 1, -1]):
            pads = row["static"]["pads"]
            for key, expected in (("X", [4.5*a, 2*a, 20]), ("Y", [1.5*a, 2*a, 10])):
                forces = [p["force_on_child_N"] for p in pads[key].values()]
                np.testing.assert_allclose(np.sum(forces, axis=0), expected, atol=1e-12)
            for p in pads["Y"].values():
                self.assertAlmostEqual(p["force_on_child_N"][2], 3e6*max(0, -p["signed_gap_m"]))
            self.assertEqual(pads["Y"]["0"]["closed"], a != -1)
        # With the fourth reaction zero, moments determine each opposite edge load.
        pads = rows[2]["static"]["pads"]["Y"]
        h = rows[2]["centres_m"][1][2] - pads["0"]["point_m"][2]
        self.assertAlmostEqual(pads["1"]["force_on_child_N"][2], (10-2*h/.036)/2)
        self.assertAlmostEqual(pads["2"]["force_on_child_N"][2], (10-(.2+1.5*h)/.04)/2)
        self.assertLess(rows[2]["natural_Hz"][0], rows[1]["natural_Hz"][0])

    def test_loss_of_constraint(self):
        job = examples.load("stage_drive")
        job["gravity_m_s2"] = [0, 0, 100]
        with self.assertRaisesRegex(ValueError, "singular guide"):
            solve(job)
        job["history"] = {}
        with self.assertRaisesRegex(ValueError, "static snapshots"):
            solve(job)


class BeamSegment(unittest.TestCase):
    def test_overhang(self):
        job = examples.load("stage_beam")
        for row in solve(job)["positions"]:
            s = row["static"]
            beam = s["beams"]["nose"]
            deflection = 5*.1**3/(3*50)
            actual = s["displacement_m"]["tip"][2] - s["displacement_m"]["nose"][2]
            self.assertAlmostEqual(actual-.1*s["pose_m_rad"][1][4], deflection, places=15)
            self.assertAlmostEqual(beam["relative_rotation_rad"][1], 5*.1**2/(2*50))
            self.assertAlmostEqual(beam["strain_energy_J"], 5*deflection/2)
            np.testing.assert_allclose(beam["force_on_tip_N"], [0, 0, 5], atol=1e-11)
            np.testing.assert_allclose(beam["moment_on_tip_Nm"], 0, atol=1e-12)

    def test_axial_and_torsion(self):
        job = examples.load("stage_beam")
        job["gravity_m_s2"] = [0]*3
        job["stages"][-1]["loads"] = [
            dict(point_m=[.14, .01, .06], force_N=[0, 0, 1]),
            dict(point_m=[.14, -.01, .06], force_N=[0, 0, -1]),
            dict(point_m=[.14, 0, .06], force_N=[7, 0, 0])]
        s = solve(job)["positions"][0]["static"]
        beam = s["beams"]["nose"]
        self.assertAlmostEqual(beam["relative_rotation_rad"][0], .02*.1/40, places=14)
        self.assertAlmostEqual(beam["moment_on_tip_Nm"][0], -.02)
        dx = s["displacement_m"]["nose"][0]-s["displacement_m"]["tip"][0]
        self.assertAlmostEqual(dx, 7*.1/7e6, places=15)
