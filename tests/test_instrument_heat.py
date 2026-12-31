import unittest
from copy import deepcopy

from os_physics import examples, instrument


class InstrumentHeat(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.job = examples.load("analysis/instrument_heat")["instrument"]
        cls.fields = examples.solve("analysis/instrument_heat")
        cls.obs = cls.fields["observations"]["optic"]
        cls.audit = cls.fields["case"]["metadata"]["instrument"]

    def test_closed_balance(self):
        audit = self.audit
        self.assertAlmostEqual(audit["registration"]["area_m2"], 1e-4)
        self.assertEqual(audit["registration"]["nodes"], [0, 2, 4, 6])
        self.assertLessEqual(audit["residuals_W"][-1], self.job["tolerance_W"])
        self.assertGreater(audit["residuals_W"][1], self.job["tolerance_W"])
        self.assertAlmostEqual(audit["applied_J"], .75)
        for stage in audit["stages"]:
            self.assertEqual(stage["missed"], [2])
            self.assertAlmostEqual(stage["reflected_W"], .75)
            self.assertAlmostEqual(stage["balance_error_W"], 0)
            self.assertAlmostEqual(stage["return_heat"]["mapped_W"], .25)
            self.assertGreater(stage["hits"][0]["point_m"][0], 0.)
            self.assertLess(stage["hits"][0]["reflected_direction"][0], -.99)
        # Adiabatic bodies, 2 W for one second then 1 W for two seconds plus light.
        history = self.fields["result"]["history"]
        self.assertAlmostEqual(sum(r["stored_J"] for r in history), 4.75)
        self.assertEqual(history[-1]["input_W"], 0.)

    def test_wrong_pick_and_partial_area(self):
        pick = self.job["pick"]
        packet = deepcopy(self.job["packet"])
        with self.assertRaisesRegex(ValueError, "successful Mech pick"):
            instrument.register(packet, dict(pick, observation_id="other"), self.obs)
        # Keep every vertex on the P1 surface but remove half the aperture.
        item = packet["instances"][0]
        item["triangle_faces"][1] = 1
        with self.assertRaisesRegex(ValueError, "incomplete coverage"):
            instrument.register(packet, pick, self.obs)

    def test_miss_and_ray_units(self):
        beam = dict(origins_m=[[-1., 2., 3.]], directions=[[1., 0., 0.]], power_W=[2.], absorptance=.5)
        record = instrument.trace(self.obs, 0, **beam)
        self.assertEqual(record["missed_W"], 2.)
        self.assertEqual(record["return_heat"]["nodal_power_W"], [0.]*4)
        with self.assertRaisesRegex(ValueError, "unit rays"):
            instrument.trace(self.obs, 0, **dict(beam, directions=[[2., 0., 0.]]))


class InstrumentPath(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.fields = examples.solve("workflow/instrument_path")["steps"]["mount"]["fields"]
        cls.audit = cls.fields["case"]["metadata"]["instrument"]
        cls.job = examples.load("workflow/instrument_path")["inputs"]["assembly"]["instrument"]

    def test_mirror_leak_and_charge(self):
        # The 0.8 W ray alone survives both reflections to the sensor.
        # Other rays miss before any, after one, and after two reflections.
        for dt, stage in zip([1, 2], self.audit["stages"], strict=True):
            self.assertEqual([r["missed"] for r in stage["hops"]], [[2], [1], [3]])
            self.assertAlmostEqual(stage["mirror_absorbed_W"], 1.4*.25+1.2*.75*.2)
            self.assertAlmostEqual(stage["missed_W"], .5+.2*.75+.4*.75*.8)
            self.assertAlmostEqual(stage["detected_W"], .8*.75*.8)
            self.assertAlmostEqual(stage["charge_C"], dt*.24)
            self.assertAlmostEqual(stage["balance_error_W"], 0)
            self.assertAlmostEqual(stage["centroid_m"][1], .0135, delta=1e-6)
            self.assertAlmostEqual(sum(stage["applied_nodal_W"]), 1.01)
        self.assertAlmostEqual(self.audit["applied_J"], 3.03)
        self.assertAlmostEqual(self.audit["charge_C"], .72)
        self.assertAlmostEqual(self.audit["detected_J"], 1.44)
        self.assertAlmostEqual(self.audit["balance_error_J"], 0.)
        self.assertAlmostEqual(sum(r["stored_J"] for r in self.fields["result"]["history"]), 7.03)
        self.assertLessEqual(self.audit["residuals_W"][-1], self.job["tolerance_W"])

    def test_no_reflection_and_invalid_path(self):
        bundle = dict(self.job["schedule"][0], absorptance=1)
        args = (self.fields["observations"], "optic", 0, bundle)
        dark = instrument.trace_path(*args, self.job["path"])
        self.assertEqual(len(dark["hops"]), 1)
        self.assertEqual(dark["current_A"], 0.)
        self.assertIsNone(dark["centroid_m"])
        self.assertAlmostEqual(dark["balance_error_W"], 0.)
        for path in [[], self.job["path"][:1], [dict(observation="optic", responsivity_A_W=1)]]:
            with self.assertRaises(ValueError):
                instrument.trace_path(*args, path)


class InstrumentScene(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.fields = examples.solve("workflow/instrument_scene")["steps"]["mount"]["fields"]
        cls.audit = cls.fields["case"]["metadata"]["instrument"]
        cls.job = examples.load("workflow/instrument_scene")["inputs"]["assembly"]["instrument"]

    def test_out_of_order(self):
        for row in self.audit["stages"]:
            self.assertAlmostEqual(row["detected_W"], .5+.8*.75*.8)
            self.assertAlmostEqual(row["blocked_W"], .2*.75+.4*.75*.8)
            self.assertAlmostEqual(row["balance_error_W"], 0.)
            self.assertEqual([(h["depth"], h["hits"][0]["ray"]) for h in row["hops"]
                              if h["observation"] == "baffle"], [(1, 1), (2, 3)])
        self.assertAlmostEqual(self.audit["charge_C"], 1.47)
        self.assertAlmostEqual(self.audit["blocked_J"], 1.17)
        self.assertAlmostEqual(sum(r["stored_J"] for r in self.fields["result"]["history"]), 9.7)

    def test_stop_moves(self):
        obs = deepcopy(self.fields["observations"])
        for vector in obs["baffle"]["history"][0]["displacement_m"]:
            vector[1] += .1
        row = instrument.trace_path(obs, "optic", 0, self.job["schedule"][0],
                                    self.job["path"], scene=self.job["scene"])
        self.assertEqual(row["blocked_W"], 0.)
        # The fourth ray now returns to the first mirror on the third hit.
        self.assertAlmostEqual(row["missed_W"], .15+.4*.75*.8*.75)
        self.assertEqual(row["hops"][-1]["observation"], "optic")
        self.assertAlmostEqual(row["balance_error_W"], 0.)

    def test_limits(self):
        args = (self.fields["observations"], "optic", 0, self.job["schedule"][0], self.job["path"])
        with self.assertRaisesRegex(ValueError, "unresolved"):
            instrument.trace_path(*args, scene=dict(stops=[], max_hits=1))
        with self.assertRaisesRegex(ValueError, "distinct"):
            instrument.trace_path(*args, scene=dict(stops=["optic"], max_hits=8))


class InstrumentCoating(unittest.TestCase):
    def test_table_coupled(self):
        fields = examples.solve("workflow/instrument_coating")["steps"]["mount"]["fields"]
        audit = fields["case"]["metadata"]["instrument"]
        for row in audit["stages"]:
            hits = row["hops"][0]["hits"]
            self.assertGreater(hits[1]["temperature_K"], hits[0]["temperature_K"])
            for hit, power in zip(hits, [.8, .2, .4], strict=True):
                self.assertAlmostEqual(hit["absorbed_W"], power*(.25+.005*(hit["temperature_K"]-300)))
            self.assertAlmostEqual(row["detected_W"], .5+.8*hits[0]["reflected_W"])
        self.assertAlmostEqual(audit["applied_J"], 5.7)
        self.assertLessEqual(audit["residuals_W"][-1], 1e-9)

    def setUp(self):
        self.face = dict(frame="bench", points_m=[[0, 0, 0], [1, 0, 0], [0, 1, 0]],
                         triangles=[[0, 1, 2]], history=[dict(temperature_K=[300, 340, 320],
                         displacement_m=[[0, 0, 0], [1, 0, 0], [0, 0, 0]])])
        self.hit = dict(triangle=0, point_m=[.5, .5, 0])
        self.law = dict(model="photonics", source="synthetic", temperature_K=[290, 340],
                        reference_K=300, wavelength_nm=600, polarization="s", substrate_n=1.5,
                        layers=[dict(n=2, k=.1, dn_per_K=.0001, dk_per_K=.001,
                                     thickness_nm=80, alpha_per_K=1e-5)])

    def test_deformed_triangle_and_exit(self):
        from unittest.mock import patch
        from os_physics import _instrument_film as film

        def synthetic(request):
            point = request["rays"][0]["point_m"]
            heat = dict(frame="bench", points_m=[point], power_W=[.2], total_W=.2)
            band = dict(incident_W=1, absorbed_W=.2, reflected_W=.3, transmitted_W=.5, uncovered_W=0)
            return dict(input=request, result=dict(heat=heat, bands=dict(incident=band),
                                                   balance_error_W=0, centroid_m=point))
        with patch.object(film, "_calculate", synthetic):
            film.coat(self.face, 0, self.hit, [.6, 0, -.8], 1, self.law)
        self.assertAlmostEqual(self.hit["temperature_K"], 320)
        self.assertAlmostEqual(self.hit["angle_deg"], 36.869897646)
        layer = self.hit["calculation"]["input"]["stack"]["layers"][0]
        self.assertAlmostEqual(layer["n"][0], 2.002)
        self.assertAlmostEqual(layer["n"][1], .12)
        self.assertAlmostEqual(layer["thickness_nm"], 80.016)
        self.assertEqual(self.hit["transmitted_W"], .5)
        self.assertEqual(self.hit["reflected_W"], .3)

    def test_bounds(self):
        from os_physics._instrument_film import coat
        with self.assertRaisesRegex(ValueError, "front-facing"):
            coat(self.face, 0, self.hit, [0, 0, 1], 1, self.law)
        with self.assertRaisesRegex(ValueError, "temperature range"):
            coat(self.face, 0, self.hit, [0, 0, -1], 1, dict(self.law, temperature_K=[290, 310]))


class InstrumentCheckpoint(unittest.TestCase):
    def test_resume(self):
        import json
        from os_physics import import_contact
        job = examples.load("analysis/instrument_heat")
        state = instrument.advance(job, 1)
        self.assertEqual(state["status"], "paused")
        checkpoint = json.loads(json.dumps(state["checkpoint"], allow_nan=False))
        with self.assertRaisesRegex(ValueError, "checkpoint"):
            instrument.advance(job, 2, dict(checkpoint, residuals_W=[]))
        changed = deepcopy(job)
        changed["instrument"]["schedule"][0]["power_W"][0] += .1
        with self.assertRaisesRegex(ValueError, "mismatched"):
            instrument.advance(changed, 2, checkpoint)
        result = instrument.advance(job, 10, checkpoint)
        self.assertEqual(result["status"], "converged")
        self.assertEqual(result["fields"], import_contact.solve(**job))

    def test_exhaustion(self):
        job = examples.load("analysis/instrument_heat")
        job["instrument"]["max_iterations"] = 2
        state = instrument.advance(job, 1)
        with self.assertRaisesRegex(ValueError, "unresolved"):
            instrument.advance(job, 1, state["checkpoint"])


class Splitter(unittest.TestCase):
    def test_reentry(self):
        fields = examples.solve("workflow/instrument_splitter")["steps"]["mount"]["fields"]
        audit = fields["case"]["metadata"]["instrument"]
        for key, value in dict(applied_J=3, blocked_J=.9, detected_J=1.8, mirror_absorbed_J=.3,
                               transmitted_J=0, balance_error_J=0, charge_C=.9).items():
            self.assertAlmostEqual(audit[key], value)
        self.assertAlmostEqual(sum(r["stored_J"] for r in fields["result"]["history"]), 7.)
        for stage in audit["stages"]:
            hits = {h["observation"]: h["hits"][0] for h in stage["hops"]}
            self.assertEqual(hits["reference"]["route"], "T")
            self.assertEqual(hits["reference"]["incident_n"], 1.5)
            self.assertEqual(hits["baffle"]["route"], "R")

    def test_snell(self):
        from os_physics._instrument_film import coat
        face = dict(frame="bench", points_m=[[0, 0, 0], [1, 0, 0], [0, 1, 0]],
                    triangles=[[0, 1, 2]], history=[dict(temperature_K=[310]*3,
                    displacement_m=[[0, 0, 0]]*3)])
        hit = dict(triangle=0, point_m=[.5, .25, 0])
        law = dict(model="table", source="synthetic", temperature_K=[300, 320],
                   absorptance=[.1, .2], transmittance=[.6, .4], reenter=True, substrate_n=1.5)
        args = face, 0, hit, [.6, 0, -.8], 2
        coat(*args, law)
        self.assertAlmostEqual(hit["transmitted_direction"][0], .4)
        self.assertAlmostEqual(hit["transmitted_W"], 1.)
        with self.assertRaisesRegex(ValueError, "passive"):
            coat(*args, dict(law, transmittance=[.91, 0]))
        with self.assertRaisesRegex(ValueError, "propagating"):
            coat(*args, dict(law, substrate_n=.5))


class JonesPath(unittest.TestCase):
    def test_retarder_and_analyzer(self):
        from math import sqrt
        # Two normal-incidence sheets. First makes circular polarization.
        # Second passes only s. Quarter-wave retardation survives propagation.
        def plane(x):
            return dict(frame="bench", face=["body", str(x)], nodes=[0, 1, 2],
                        points_m=[[x, 0., 0.], [x, 0., 1.], [x, 1., 0.]],
                        triangles=[[0, 1, 2]], history=[dict(time_s=1, temperature_K=[300]*3,
                        displacement_m=[[0., 0., 0.]]*3)])
        observations = dict(plate=plane(1.), analyzer=plane(2.), sensor=plane(3.))
        beam = dict(origins_m=[[0., .2, .3]], directions=[[1., 0., 0.]], power_W=[2.],
                    absorptance=0., jones_xyz=[[[0, 0], [sqrt(.5), 0], [sqrt(.5), 0]]])
        path = [dict(observation="analyzer", absorptance=0), dict(observation="sensor", responsivity_A_W=1)]
        law = dict(model="table", source="synthetic", temperature_K=[290, 310],
                   absorptance=[0., 0.], transmittance=[1., 1.], reenter=True)
        plate = dict(law, channels=dict(s={}, p=dict(t_phase_rad=1.5707963267948966)))
        analyzer = dict(law, channels=dict(s={}, p=dict(transmittance=[0., 0.], absorptance=[1., 1.])))
        scene = dict(stops=[], max_hits=3, coatings=dict(plate=plate, analyzer=analyzer))
        args = observations, "plate", 0, beam, path
        stage = instrument.trace_path(*args, scene=scene)
        self.assertAlmostEqual(stage["detected_W"], 1.)
        self.assertAlmostEqual(stage["mirror_absorbed_W"], 1.)
        self.assertAlmostEqual(stage["balance_error_W"], 0.)
        self.assertAlmostEqual(stage["hops"][1]["hits"][0]["jones_xyz"][1][1], sqrt(.5))
        self.assertEqual(stage["hops"][2]["hits"][0]["route"], "TT")
        beam["jones_xyz"] = [[[1, 0], [0, 0], [0, 0]]]
        with self.assertRaisesRegex(ValueError, "transverse"):
            instrument.trace_path(*args, scene=scene)

    def test_circular_splitter(self):
        fields = examples.solve("workflow/instrument_jones")["steps"]["mount"]["fields"]
        audit = fields["case"]["metadata"]["instrument"]
        self.assertAlmostEqual(audit["detected_J"], 1.5)
        self.assertAlmostEqual(audit["blocked_J"], 1.2)
        self.assertAlmostEqual(audit["balance_error_J"], 0.)
        for row in audit["stages"]:
            first, transmitted, reflected = [hop["hits"][0] for hop in row["hops"]]
            self.assertAlmostEqual(first["incident_s_fraction"], .5)
            for hit, fraction in ((transmitted, .8), (reflected, .125)):
                s = first["s_axis"]
                field = [complex(*x) for x in hit["jones_xyz"]]
                self.assertAlmostEqual(abs(sum(a*b for a, b in zip(s, field)))**2, fraction)
                self.assertAlmostEqual(abs(sum(a*b for a, b in zip(hit["incident_direction"], field))), 0.)

    def test_mixed_splitter_heat(self):
        fields = examples.solve("workflow/instrument_mixed")["steps"]["mount"]["fields"]
        audit = fields["case"]["metadata"]["instrument"]
        # 75% z polarized, 25% in plane. Allow small rotations of the hot face.
        self.assertAlmostEqual(audit["detected_J"], 3*(.75*.8+.25*.2), places=6)
        self.assertAlmostEqual(audit["blocked_J"], 3*(.75*.1+.25*.7), places=6)
        self.assertAlmostEqual(audit["mirror_absorbed_J"], .3)
        self.assertAlmostEqual(audit["applied_J"], 3.)
        self.assertAlmostEqual(audit["balance_error_J"], 0.)
        for stage in audit["stages"]:
            first, transmitted, reflected = [hop["hits"][0] for hop in stage["hops"]]
            for hit, z_power in ((transmitted, .6/.65), (reflected, .075/.25)):
                c = hit["coherency_xyz"]
                self.assertAlmostEqual(sum(c[i][i][0] for i in range(3)), 1.)
                self.assertAlmostEqual(c[2][2][0], z_power, places=6)

    def test_partial_retardance(self):
        from os_physics._instrument_jones import initial, scatter
        from math import pi
        face = dict(frame="bench", points_m=[[0, 0, 0], [1, 0, 0], [0, 1, 0]],
                    triangles=[[0, 1, 2]], history=[dict(temperature_K=[310]*3,
                    displacement_m=[[0, 0, 0]]*3)])
        law = dict(model="table", source="synthetic", temperature_K=[290, 320],
                   absorptance=[0., 0.], transmittance=[1., 1.], reenter=True,
                   channels=dict(s={}, p=dict(t_phase_rad=pi/2)))
        # Equal mixture of unpolarized and 45-degree linear light.
        c = [[[.5, 0], [.25, 0], [0, 0]], [[.25, 0], [.5, 0], [0, 0]], [[0, 0]]*3]
        d = [0., 0., -1.]
        fields = initial(dict(coherency_xyz=[c], directions=[d]))
        hit = dict(triangle=0, point_m=[.5, .25, 0], coherency_xyz=fields[0],
                   reflected_direction=[0., 0., 1.])
        scatter(face, 0, hit, d, 2., law)
        out = hit["transmitted_coherency_xyz"]
        self.assertAlmostEqual(out[0][1][0], 0.)
        self.assertAlmostEqual(out[0][1][1], .25)
        self.assertAlmostEqual(out[1][0][1], -.25)
        for i, j, value in [(0, 1, .4), (0, 0, .6), (0, 1, .8), (2, 2, .1)]:
            bad = deepcopy(c)
            bad[i][j] = [value, 0]
            if value == .8:
                bad[j][i] = [value, 0]
            with self.assertRaisesRegex(ValueError, "coherency_xyz"):
                initial(dict(coherency_xyz=[bad], directions=[d]))


class ReverseStack(unittest.TestCase):
    def setUp(self):
        def plane(z):
            return dict(frame="bench", face=["window", str(z)], nodes=[0, 1, 2],
                        points_m=[[0., 0., z], [2., 0., z], [0., 2., z]],
                        triangles=[[0, 1, 2]], history=[dict(time_s=1, temperature_K=[300]*3,
                        displacement_m=[[0., 0., 0.]]*3)])
        self.faces = dict(sheet=plane(0.), sensor=plane(.5))
        self.path = [dict(observation="sensor", responsivity_A_W=.5)]
        self.beam = dict(origins_m=[[.1, .2, -.5]], directions=[[.6, 0., .8]], power_W=[2.],
                         absorptance=0., incident_n=1.5)
        front = dict(model="table", source="synthetic", temperature_K=[290, 310],
                     absorptance=[.2, .2], transmittance=[.65, .65], reenter=True, substrate_n=1.5)
        back = dict(front, incident_n=1.5, substrate_n=1., absorptance=[.1, .1])
        self.scene = dict(stops=[], max_hits=2, coatings=dict(sheet=front),
                          back_coatings=dict(sheet=back))

    def run_scene(self):
        return instrument.trace_path(self.faces, "sheet", 0, self.beam, self.path, scene=self.scene)

    def test_exit_from_glass(self):
        from math import sqrt
        # Glass to air, sin(theta_out) = 0.9. Reflection stays in glass.
        for polarized in (False, True):
            if polarized:
                self.beam["jones_xyz"] = [[[0, 0], [1, 0], [0, 0]]]
                self.scene["back_coatings"]["sheet"]["channels"] = dict(
                    s=dict(transmittance=[.7, .7]), p={})
            stage = self.run_scene()
            sheet, sensor = stage["hops"]
            self.assertEqual(sheet["hits"][0]["coating_side"], "back")
            self.assertAlmostEqual(sheet["return_heat"]["mapped_W"], .2)
            self.assertAlmostEqual(stage["detected_W"], 1.4 if polarized else 1.3)
            self.assertAlmostEqual(sensor["hits"][0]["point_m"][0], .475+.45/sqrt(.19))
            self.assertEqual(sensor["hits"][0]["incident_n"], 1.)
            self.assertAlmostEqual(sensor["hits"][0]["optical_path_m"], 1.5*.5/.8+.5/sqrt(.19), places=13)
            self.assertEqual(stage["exits"][0]["incident_n"], 1.5)
            self.assertAlmostEqual(stage["balance_error_W"], 0.)

    def test_two_port_channels(self):
        from math import asin, degrees

        def packet(pol, sign):
            return dict(input=dict(task="filmports", wavelength_nm=532, polarization=pol,
                                   angle_deg=degrees(asin(.9)), incident_n=1., substrate_n=1.5),
                        result=dict(basis="tangential-"+pol, rear_angle_deg=degrees(asin(.6)),
                                    kx_over_k0=.9, reference_planes_nm=[0, 0],
                                    S=[[[.3,0], [0,sign*.8]], [[0,sign*.8], [.3,0]]]))

        s, p = packet("s", 1), packet("p", -1)
        opts = dict(source="synthetic", temperature_K=[290,310])
        self.scene.update(instrument.filmports("sheet", s, p, **opts))
        self.beam["jones_xyz"] = [[[0,0],[1,0],[0,0]]]
        stage = self.run_scene()
        hit = stage["hops"][0]["hits"][0]
        self.assertAlmostEqual(stage["detected_W"], 1.28)
        self.assertAlmostEqual(hit["absorbed_W"], .54)
        self.assertAlmostEqual(hit["transmitted_jones_xyz"][1][1], 1.)
        self.beam["directions"] = [[0,0,1]]
        with self.assertRaisesRegex(ValueError, "angle tolerance"):
            self.run_scene()
        p["result"]["S"][0][0][0] = 1.
        with self.assertRaisesRegex(ValueError, "passive"):
            instrument.filmports("sheet", s, p, **opts)

    def test_grid_reverse_momentum_temperature_and_phase_wrap(self):
        from math import asin, degrees
        import json

        def packets(x, t):
            amp = .4+.1*x+.05*t
            z = [-amp, .02*(2*t-1)]
            return [dict(input=dict(task="filmports", wavelength_nm=532, polarization=pol,
                                    angle_deg=degrees(asin((.8+.2*x)/1.1)), incident_n=1.1, substrate_n=1.5),
                         result=dict(basis="tangential-"+pol,
                                     rear_angle_deg=degrees(asin((.8+.2*x)/1.5)),
                                     kx_over_k0=.8+.2*x, reference_planes_nm=[0, 10+t],
                                     S=[[[0,0], z], [z, [.1,0]]])) for pol in ("s", "p")]

        rows = [[packets(x, t) for x in (0, 1)] for t in (0, 1)]
        opts = dict(source="synthetic", temperature_K=[290, 310])
        scene = instrument.filmports_grid("sheet", rows, **opts)
        self.scene.update(json.loads(json.dumps(scene)))
        self.beam["jones_xyz"] = [[[0,0],[1,0],[0,0]]]
        result = self.run_scene()
        hit = result["hops"][0]["hits"][0]
        mean = sum(a*a+.02**2 for a in (.4, .5, .45, .55))/4
        self.assertAlmostEqual(result["detected_W"], 2*mean)
        self.assertAlmostEqual(hit["absorbed_W"], 2*(.99-mean))
        self.assertAlmostEqual(hit["transmitted_jones_xyz"][1][0], -1.)
        self.assertEqual(hit["unit_probes"]["s"]["reference_planes_nm"], [0., 10.5])
        self.beam["directions"] = [[0,0,1]]
        with self.assertRaisesRegex(ValueError, "momentum"):
            self.run_scene()
        with self.assertRaisesRegex(ValueError, "increasing front"):
            instrument.filmports_grid("sheet", [rows[0], rows[1][::-1]], **opts)

    def test_dont_reuse_front(self):
        self.beam["incident_n"] = 1.
        with self.assertRaisesRegex(ValueError, "incoming medium"):
            self.run_scene()
        self.scene.pop("back_coatings")
        with self.assertRaisesRegex(ValueError, "back_coatings"):
            self.run_scene()


class BulkAbsorption(unittest.TestCase):
    def test_bulk_workflow(self):
        from math import exp
        fields = examples.solve("workflow/instrument_bulk")["steps"]["mount"]["fields"]
        audit = fields["case"]["metadata"]["instrument"]
        self.assertAlmostEqual(audit["applied_J"], 3.)
        self.assertAlmostEqual(audit["balance_error_J"], 0.)
        self.assertAlmostEqual(audit["detected_J"]+audit["bulk_absorbed_J"], 1.95, places=6)
        for stage in audit["stages"]:
            path = sum(s["length_m"] for s in stage["bulk_segments"] if s["route"] == "T")
            first = stage["hops"][0]["hits"][0]
            self.assertAlmostEqual(stage["detected_W"], first["transmitted_W"]*exp(-50*path))
            self.assertAlmostEqual(sum(stage["bulk_nodal_W"]), stage["bulk_absorbed_W"])
            self.assertGreater(stage["bulk_cell_tests"], 0)

    def test_shared_face_moment_and_escape(self):
        from math import exp
        from os_physics._instrument_bulk import Bulk
        law = dict(glass=dict(absorption_per_m=2., source="synthetic"))
        mesh = dict(nodes_m=[[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [0, 0, -1]],
                    tetrahedra=[[0, 1, 2, 3], [0, 2, 1, 4]], cell_bodies=["glass"]*2, frame="lab")
        bulk = Bulk(law, mesh, "lab")
        out = bulk.propagate([-1., .25, 0.], [1., 0., 0.], float("inf"), 1., 0, "", 1e-9)
        self.assertAlmostEqual(out, exp(-1.5))
        # Exact integral of x * 2 exp(-2x) from 0 to .75.
        self.assertAlmostEqual(bulk.power[1], .5-1.25*exp(-1.5))
        self.assertAlmostEqual(bulk.power[2], .25*(1-out))
        self.assertAlmostEqual(bulk.power.sum(), 1-out)
        self.assertEqual(len(bulk.segments), 1)
        with self.assertRaisesRegex(ValueError, "absorption_per_m"):
            Bulk(dict(glass=dict(source="bad", absorption_per_m=-1)), mesh, "lab")
        with self.assertRaisesRegex(ValueError, "frame"):
            Bulk(law, mesh, "other")

    def test_tensor_gradient(self):
        from math import erf, exp, sqrt, pi
        from os_physics._instrument_bulk import Bulk
        mesh = dict(nodes_m=[[0,0,0],[1,0,0],[0,1,0],[0,0,1]], tetrahedra=[[0,1,2,3]],
                    cell_bodies=["glass"], frame="lab", temperature_K=[300,320,320,300])
        law = dict(glass=dict(source="synthetic", temperature_K=[300,310,320],
                              absorption_per_m=[[[a,0,0],[0,2,0],[0,0,0]] for a in (0,1,2)]))
        bulk = Bulk(law, mesh, "lab")
        out = bulk.propagate([0,0,0], [1,0,0], 1., 1., 0, "", 1e-10)
        # mu=2x, survival exp(-x^2), with a knot at x=.5.
        self.assertAlmostEqual(out, exp(-1))
        self.assertAlmostEqual(bulk.power[1], sqrt(pi)/2*erf(1)-exp(-1))
        self.assertEqual(len(bulk.segments), 2)
        reverse = Bulk(law, mesh, "lab")
        self.assertAlmostEqual(reverse.propagate([1,0,0], [-1,0,0], 1., 1., 0, "", 1e-10), out)
        transverse = Bulk(law, mesh, "lab")
        self.assertAlmostEqual(transverse.propagate([0,0,0], [0,1,0], 1., 1., 0, "", 1e-10), exp(-2))
        mesh["temperature_K"][1] = 321
        with self.assertRaisesRegex(ValueError, "outside"):
            Bulk(law, mesh, "lab").propagate([0,0,0], [1,0,0], 1., 1., 0, "", 1e-10)

    def test_directional_feedback(self):
        fields = examples.solve("workflow/instrument_tensor")["steps"]["mount"]["fields"]
        audit = fields["case"]["metadata"]["instrument"]
        self.assertAlmostEqual(audit["detected_J"]+audit["bulk_absorbed_J"], 1.95, places=6)
        self.assertGreater(audit["bulk_absorbed_J"], .80)
        self.assertAlmostEqual(audit["balance_error_J"], 0.)


class ElectricLoss(unittest.TestCase):
    def test_rotated_absorption_and_heat_centroid(self):
        from math import exp, sqrt
        from os_physics._instrument_bulk import Bulk
        # Material x rotates onto lab y. Lab z path, equal x and y intensities.
        mesh = dict(reference_nodes_m=[[0,0,0],[1,0,0],[0,1,0],[0,0,1]],
                    nodes_m=[[0,0,0],[0,1,0],[-1,0,0],[0,0,1]], tetrahedra=[[0,1,2,3]],
                    cell_bodies=["glass"], frame="lab")
        law = dict(glass=dict(source="synthetic", electric_loss_per_m=[[2,0,0],[0,0,0],[0,0,0]]))
        for mixed in (True, False):
            bulk = Bulk(law, mesh, "lab")
            field = ([[[.5,0],[0,0],[0,0]], [[0,0],[.5,0],[0,0]], [[0,0]]*3] if mixed else
                     [[sqrt(.5),0],[0,sqrt(.5)],[0,0]])
            watts = bulk.propagate([0,0,0], [0,0,1], 1., 2., 0, "", 1e-10, field)
            self.assertAlmostEqual(watts, 1+exp(-2))
            self.assertAlmostEqual(bulk.power.sum(), 2-watts)
            self.assertAlmostEqual(bulk.power[3], .5-1.5*exp(-2))
            self.assertAlmostEqual(field[1][1][0] if mixed else field[1][1]**2, exp(-2)/watts)
        mesh["reference_nodes_m"] = None
        with self.assertRaisesRegex(ValueError, "reference_nodes"):
            Bulk(law, mesh, "lab")

    def test_mixed_feedback(self):
        from os_physics import workflow
        from math import exp
        job = examples.load("workflow/instrument_tensor")
        bulk = job["inputs"]["assembly"]["instrument"]["scene"]["bulk"]
        bulk["hot"] = dict(source="synthetic", electric_loss_per_m=[[0,0,0],[0,0,0],[0,0,100]])
        fields = workflow.solve(**job)["steps"]["mount"]["fields"]
        audit = fields["case"]["metadata"]["instrument"]
        self.assertAlmostEqual(audit["balance_error_J"], 0.)
        self.assertAlmostEqual(audit["applied_J"], 3.)
        for stage in audit["stages"]:
            path = sum(s["length_m"] for s in stage["bulk_segments"] if s["route"] == "T")
            # Small rotations perturb z slightly.
            z = .6*exp(-100*path)
            first, detector = [hop["hits"][0] for hop in stage["hops"][:2]]
            self.assertAlmostEqual(stage["detected_W"], z+.05, places=6)
            self.assertAlmostEqual(first["transmitted_coherency_xyz"][2][2][0], .6/.65, places=6)
            self.assertAlmostEqual(detector["coherency_xyz"][2][2][0], z/(z+.05), places=6)


class BulkRetardance(unittest.TestCase):
    def setUp(self):
        self.nodes = [[0,0,0],[1,0,0],[0,1,0],[0,0,1]]
        self.mesh = dict(reference_nodes_m=self.nodes, nodes_m=self.nodes,
                         tetrahedra=[[0,1,2,3]], cell_bodies=["glass"], frame="lab")

    def test_rotating_quarter_wave(self):
        from math import pi, sqrt
        from os_physics._instrument_bulk import Bulk
        self.mesh["nodes_m"] = [[0,0,0],[0,1,0],[-1,0,0],[0,0,1]]
        law = dict(source="synthetic", electric_phase_rad_per_m=[[pi/2,0,0],[0,0,0],[0,0,0]])
        for mixed in (False, True):
            field = ([[[.5,0],[.25,0],[0,0]], [[.25,0],[.5,0],[0,0]], [[0,0]]*3] if mixed
                     else [[sqrt(.5),0],[sqrt(.5),0],[0,0]])
            bulk = Bulk(dict(glass=law), self.mesh, "lab")
            watts = bulk.propagate([0,0,0], [0,0,1], 1., 2., 0, "", 1e-10, field)
            self.assertEqual(watts, 2.)
            self.assertEqual(bulk.power.sum(), 0.)
            self.assertAlmostEqual(field[0][1][1] if mixed else field[1][1], -.25 if mixed else sqrt(.5))
            self.assertIsNone(bulk.segments[0]["heat_centroid_fraction"])
        law["electric_phase_rad_per_m"][0][1] = 1.
        with self.assertRaisesRegex(ValueError, "symmetric electric_phase"):
            Bulk(dict(glass=law), self.mesh, "lab")

    def test_noncommuting_heat_moment(self):
        from math import e
        from os_physics._instrument_bulk import Bulk
        # exp(Gz) acting on y equals exp(-z/2) (iz/2, 1+z/2).
        # Power density lost is z² exp(-z)/2. Integrate its first moment.
        law = dict(source="synthetic", electric_phase_rad_per_m=[[0,.5,0],[.5,0,0],[0,0,0]],
                   electric_loss_per_m=[[2,0,0],[0,0,0],[0,0,0]])
        for mixed in (False, True):
            field = ([[[0,0]]*3, [[0,0],[1,0],[0,0]], [[0,0]]*3] if mixed
                     else [[0,0],[1,0],[0,0]])
            bulk = Bulk(dict(glass=law), self.mesh, "lab")
            watts = bulk.propagate([0,0,0], [0,0,1], 1., 1., 0, "", 1e-10, field)
            self.assertAlmostEqual(watts, 2.5/e, places=13)
            self.assertAlmostEqual(bulk.power.sum(), 1-2.5/e, places=13)
            self.assertAlmostEqual(bulk.power[3], 3-8/e, places=13)
            self.assertAlmostEqual(field[0][0][0] if mixed else field[0][1]**2, .1)

    def test_retardance_workflow(self):
        from os_physics import workflow
        job = examples.load("workflow/instrument_tensor")
        bulk = job["inputs"]["assembly"]["instrument"]["scene"]["bulk"]
        bulk["hot"] = dict(source="synthetic single wavelength",
            electric_loss_per_m=[[0,0,0],[0,0,0],[0,0,100]],
            electric_phase_rad_per_m=[[0,0,0],[0,0,150],[0,150,0]])
        audit = workflow.solve(**job)["steps"]["mount"]["fields"]["case"]["metadata"]["instrument"]
        self.assertAlmostEqual(audit["detected_J"]+audit["bulk_absorbed_J"], 1.95, places=6)
        self.assertAlmostEqual(audit["balance_error_J"], 0.)
        self.assertLess(audit["bulk_absorbed_J"], .8)
        for stage in audit["stages"]:
            self.assertAlmostEqual(sum(stage["bulk_nodal_W"]), stage["bulk_absorbed_W"])
            self.assertTrue(any("phase_matrix_rad" in s for s in stage["bulk_segments"]))


class CoherentPorts(unittest.TestCase):
    def setUp(self):
        self.hit = dict(incident_direction=[0,0,1], incident_W=2.,
                        jones_xyz=[[1,0],[0,0],[0,0]])
        q = 2**-.5
        self.spec = dict(source="matched synthetic modes", wavelength_m=532e-9,
                         optical_offsets_m=[0,0], unitary=[[[q,0],[q,0]],[[q,0],[-q,0]]])

    def test_phase_scan(self):
        for shift, expected in [(0.,4.),(.25,2.),(.5,0.)]:
            self.spec["optical_offsets_m"][1] = shift*532e-9
            r = instrument.combine([self.hit]*2, **self.spec)
            self.assertAlmostEqual(r["ports"][0]["incident_W"], expected)
            self.assertAlmostEqual(r["ports"][1]["incident_W"], 4-expected)
            self.assertAlmostEqual(r["balance_error_W"], 0.)

    def test_distinguishable_and_invalid_ports(self):
        other = dict(self.hit, jones_xyz=[[0,0],[0,1],[0,0]])
        for port in instrument.combine([self.hit, other], **self.spec)["ports"]:
            self.assertAlmostEqual(port["interference_W"], 0.)
        with self.assertRaisesRegex(ValueError, "align"):
            instrument.combine([self.hit, dict(other, incident_direction=[0,0,-1])], **self.spec)
        self.spec["unitary"][0][0] = [0,0]
        with self.assertRaisesRegex(ValueError, "unitary"):
            instrument.combine([self.hit, other], **self.spec)

    def test_complex_visibility(self):
        self.spec.pop("optical_offsets_m")
        a = dict(self.hit, optical_path_m=0.)
        b = dict(self.hit, optical_path_m=133e-9)
        gamma = [[[1,0],[0,.5]],[[0,-.5],[1,0]]]
        r = instrument.combine([a,b], coherence=gamma, **self.spec)
        for port, expected in zip(r["ports"], [3.,1.]):
            self.assertAlmostEqual(port["incident_W"], expected)
            self.assertAlmostEqual(port["coherency_xyz"][0][0][0], 1.)
        gamma[0][1][1], gamma[1][0][1] = 1.2,-1.2
        with self.assertRaisesRegex(ValueError, "semidefinite"):
            instrument.combine([a,b], coherence=gamma, **self.spec)

    def test_incoherent_orthogonal_ports(self):
        b = dict(self.hit, jones_xyz=[[0,0],[1,0],[0,0]])
        gamma = [[[1,0],[0,0]],[[0,0],[1,0]]]
        for port in instrument.combine([self.hit,b], coherence=gamma, **self.spec)["ports"]:
            self.assertAlmostEqual(port["incident_W"], 2.)
            self.assertAlmostEqual(port["coherency_xyz"][0][0][0], .5)
            self.assertAlmostEqual(port["coherency_xyz"][0][1][0], 0.)


    def test_sampled_modes(self):
        modes = dict(area_m2=[1.,3.], profiles=[[[1,0],[1,0]],[[0,1],[0,0]]])
        self.spec["optical_offsets_m"][0] = 133e-9
        r = instrument.combine([self.hit]*2, **self.spec, spatial_modes=modes)
        self.assertAlmostEqual(r["mode_overlap"][0][1][1], -.5)
        self.assertAlmostEqual(r["ports"][0]["incident_W"], 3.)
        gamma = [[[1,0],[.5,0]],[[.5,0],[1,0]]]
        r = instrument.combine([self.hit]*2, **self.spec, spatial_modes=modes, coherence=gamma)
        self.assertAlmostEqual(r["ports"][0]["incident_W"], 2.5)
        modes["profiles"][0] = [[0,0],[0,0]]
        with self.assertRaisesRegex(ValueError, "intensity"):
            instrument.mode_overlap(**modes)

    def test_cascade(self):
        stage = dict(unitary=self.spec.pop("unitary"))
        b = dict(self.hit, incident_W=0.)
        for path, expected in [(0.,2.),(266e-9,0.)]:
            first, last = instrument.cascade([self.hit,b],
                [stage,dict(stage,path_m=[0.,path])], **self.spec)
            self.assertAlmostEqual(first["cross_xyz_W"][0][1][0][0][0], 1.)
            self.assertAlmostEqual(last["ports"][0]["incident_W"], expected)
            self.assertAlmostEqual(last["ports"][1]["incident_W"], 2.-expected)
            self.assertAlmostEqual(last["balance_error_W"], 0.)


    def test_walkoff_recovery(self):
        import numpy as np
        splitter = dict(unitary=self.spec.pop("unitary"))
        shift = dict(unitary=[[[1,0],[0,0]],[[0,0],[1,0]]],
                     walkoff_m=[[0,0],[.001,0]])
        profiles = np.zeros((2,3,5,2))
        profiles[:,1,1,0] = 1
        kw = dict(self.spec, profiles=profiles, pitch_m=[.001,.002])
        hits = [self.hit, dict(self.hit,incident_W=0.)]
        first, middle, last = instrument.grid_cascade(hits,[splitter,shift,splitter],**kw)
        self.assertAlmostEqual(middle["pixel_W"][1][1][2],1.)
        np.testing.assert_allclose(last["port_W"], [1,1])
        self.assertAlmostEqual(last["balance_error_W"],0.)
        back = dict(shift,walkoff_m=[[0,0],[-.001,0]])
        rows = instrument.grid_cascade(hits,[splitter,shift,back,splitter],**kw)
        np.testing.assert_allclose(rows[-1]["port_W"], [2,0], atol=1e-14)

    def test_grid_coherence(self):
        import numpy as np
        stage = dict(unitary=self.spec.pop("unitary"),fresnel_m=[.2,.2])
        profiles = np.array([[[[1,0],[1,0]]],[[[0,1],[0,0]]]])
        self.spec["optical_offsets_m"][0] = 133e-9
        gamma = [[[1,0],[.5,0]],[[.5,0],[1,0]]]
        first, = instrument.grid_cascade([self.hit]*2,[stage],profiles=profiles,
            pitch_m=[1e-4,1e-4],coherence=gamma,**self.spec)
        expected = instrument.combine([self.hit]*2,unitary=stage["unitary"],coherence=gamma,
            spatial_modes=dict(profiles=profiles[:,0],area_m2=[1.,1.]),cross_output=True,**self.spec)
        np.testing.assert_allclose(first["cross_xyz_W"],expected["cross_xyz_W"],atol=1e-14)


    def test_slab_ports(self):
        import numpy as np
        stage = dict(unitary=self.spec["unitary"])
        for pol in ("TE","TM"):
            field = [[1,0],[0,0],[0,0]]
            partner = [[-2e6 if pol=="TE" else 2e6,0],[0,0],[0,0]]
            mode = dict(order=0, n_eff=2., beta_rad_m=4*np.pi/1e-6, power_W_m=1.,
                        fields=dict(E_V_m=field,H_A_m=partner))
            report = dict(method="cell-centered-flux-sturm",polarization=pol,spacing_nm=1000,
                          wavelength_nm=1000,x_nm=[-1000,0,1000],modes=[mode],warnings=[])
            def run(**kw):
                return instrument.guided_cascade(report,[0,0],[1,1],[stage],source="slab",**kw)
            np.testing.assert_allclose(run(lengths_m=[0,2.5e-7])["stages"][0]["port_W"],
                                       [0,2],atol=1e-14)
            stage["walkoff_m"] = [[0,0],[1e-6,0]]
            np.testing.assert_allclose(run()["stages"][0]["port_W"],[1,1])
            stage.pop("walkoff_m")
            partner[0][0] *= -1
            with self.assertRaisesRegex(ValueError,"forward"):
                run()


    def test_finite_ports(self):
        import numpy as np
        self.spec.pop("unitary")
        identity = dict(unitary=[[[1,0],[0,0]],[[0,0],[1,0]]])
        shift = dict(identity, walkoff_m=[[1,0],[0,-2]],
                     reflectance=[[[0,.25]],[[0,0]]],absorptance=[[[0,.5]],[[0,0]]])
        def run():
            return instrument.grid_cascade([self.hit]*2,[shift,identity],
                profiles=[[[[1,0],[1,0]]]]*2,pitch_m=[1,1],finite=True,**self.spec)
        first,last = run()
        np.testing.assert_allclose(first["escaped_W"],[1,2])
        np.testing.assert_allclose(first["reflected_W"],[.25,0])
        np.testing.assert_allclose(first["absorbed_W"],[.5,0])
        np.testing.assert_allclose(last["pixel_W"],[[[0,.25]],[[0,0]]])
        self.assertAlmostEqual(last["balance_error_W"],0)
        shift["walkoff_m"][0][0] = .1
        with self.assertRaisesRegex(ValueError,"integer"):
            run()

    def test_solid_stop(self):
        from os_physics import mesh, quadratic_heat
        import numpy as np
        block = mesh.solve([1,1,1],[1,1,1],"lab")
        stage = dict(source="synthetic",pitch_m=[.4,.6],pixel_W=[[[2.,0.,0.,1.]]])
        faces = block["faces"]["z-"]+block["faces"]["z+"]
        options = dict(nodes_m=block["nodes_m"],faces=faces,origin_m=[0,0,.5],
                       frame="lab",absorptance=[1.,1.,.25,.25])
        stop = instrument.solid_stop(stage,0,max_hits=2,**options)
        self.assertAlmostEqual(stop["escaped_W"],1.)
        self.assertAlmostEqual(stop["balance_error_W"],0.)
        self.assertAlmostEqual(sum(stop["absorbed_W"][:2]),1.5)
        self.assertAlmostEqual(sum(stop["absorbed_W"][2:]),.5)
        self.assertAlmostEqual(instrument.solid_stop(stage,0,max_hits=1,
                                                     **options)["unresolved_W"],1.5)
        heat = quadratic_heat.solve(block["nodes_m"],block["tetrahedra"],[0]*6,[1],300,
            fluxes=stop["fluxes"],initial_K=300,times_s=[0,2],capacity_J_m3K=[1])
        self.assertAlmostEqual(heat["history"][0]["storage_W"]*2,4.)
        options["displacement_m"] = np.tile([2.,0,0],(8,1))
        self.assertAlmostEqual(instrument.solid_stop(stage,0,max_hits=2,**options)["escaped_W"],3.)

    def test_absorber_heat(self):
        from os_physics import mesh, quadratic_heat
        import numpy as np
        splitter = dict(unitary=self.spec.pop("unitary"))
        mask = dict(unitary=splitter["unitary"],absorptance=[[[0,0]],[[1,.5]]])
        profiles = [[[[1,0],[1,0]]]]*2
        first,last = instrument.grid_cascade([self.hit,dict(self.hit,incident_W=0.)],
            [mask,splitter],profiles=profiles,pitch_m=[.5,1],**self.spec)
        self.assertEqual(first["absorbed_W"],[0.,0.])
        first,last,after = instrument.grid_cascade([self.hit,dict(self.hit,incident_W=0.)],
            [splitter,mask,splitter],profiles=profiles,pitch_m=[.5,1],**self.spec)
        np.testing.assert_allclose(last["absorbed_pixel_W"][1],[[.5,.25]])
        self.assertAlmostEqual(sum(last["port_W"]),1.25)
        self.assertAlmostEqual(last["balance_error_W"],0.)
        self.assertAlmostEqual(after["balance_error_W"],0.)
        self.assertAlmostEqual(after["cumulative_absorbed_W"],.75)
        block = mesh.solve([1,1,1],[1,1,1],"lab")
        screen = dict(nodes_m=block["nodes_m"],faces=block["faces"]["z-"],origin_m=[0,0])
        fluxes = instrument.absorber_flux(last,1,**screen)
        np.testing.assert_allclose(sorted(f["inward_W_m2"] for f in fluxes),[.625,.875])
        heat = quadratic_heat.solve(block["nodes_m"],block["tetrahedra"],[0]*6,[1],300,
            fluxes=fluxes,initial_K=300,times_s=[0,2],capacity_J_m3K=[1])
        self.assertAlmostEqual(heat["history"][0]["storage_W"]*2,1.5)
        with self.assertRaisesRegex(ValueError,"coverage"):
            instrument.absorber_flux(last,1,**dict(screen,origin_m=[.1,0]))


class Receiver(unittest.TestCase):
    def test_displacement_only(self):
        from unittest.mock import patch
        import numpy as np
        row = dict(time_s=1., displacement_m=[[0,0,.003]]*3)
        face = dict(points_m=[[0,0,0],[1,0,0],[0,1,0]], triangles=[[0,1,2]], history=[row])
        args = face, 0, [[.1,.2,.01]], [[0,0,-1]], [1.], .5
        with patch.object(instrument, "_native", return_value=[None]) as native:
            instrument.trace(*args, backend="optics")
            local, pose = native.call_args.args[:2]
            np.testing.assert_allclose(local[:,2], .003)
            np.testing.assert_array_equal(pose["rotation"], np.eye(3))
            row["translation_m"] = [0,0,.003]
            with self.assertRaisesRegex(ValueError, "complete pose"):
                instrument.trace(*args, backend="optics")
