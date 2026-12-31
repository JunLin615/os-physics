import tempfile
import unittest
from pathlib import Path

import numpy as np

from os_physics import cad, solve

try:
    import gmsh
except (ImportError, OSError):
    gmsh = None


class Binding(unittest.TestCase):
    def test_swept_shadow(self):
        # Unit screen uncovers 0..t of a unit receiver. Both also translate
        # by t in x so the visible strip in space is [t, 2t].
        x = np.array([[a, b, c] for c in range(2) for b in range(2) for a in range(2)])
        end = x.copy()
        end[:, 0] += 1+x[:, 2]
        faces = [[0, 1, 3], [0, 3, 2]]
        options = dict(faces=faces, lower_m=[-1]*3, upper_m=[4]*3, ray_direction=[0, 0, -1],
                       opaque_faces=faces+[[4, 5, 7], [4, 7, 6]])
        row = cad.swept_window(x, end, sweep_intervals=1, **options)
        self.assertAlmostEqual(row["projected_area_m2"], .5)
        np.testing.assert_allclose(row["projected_centroid_m"], [1, .5, 0])
        q = np.array(row["nodal_projected_area_m2"])
        np.testing.assert_allclose(q @ x, [1/6, .25, 0])
        self.assertEqual(sum(q[4:]), 0)
        hidden = cad.swept_window(x, x, sweep_intervals=1, **options)
        self.assertIsNone(hidden["projected_centroid_m"])
        with self.assertRaisesRegex(ValueError, "sweep_intervals"):
            cad.swept_window(x, end, sweep_intervals=0, **options)

    def test_ambiguous_or_reused(self):
        face = dict(type="Plane", center_mm=[0]*3, bounds_mm=[0]*6, area_mm2=2.)
        with self.assertRaisesRegex(ValueError, "review"):
            cad._match({1: face, 2: face}, {"clamp": [face]}, 0, 0)
        with self.assertRaisesRegex(ValueError, "review"):
            cad._match({1: face}, {"clamp": [face, face]}, 0, 0)


@unittest.skipUnless(gmsh, "optional Gmsh STEP importer")
class Step(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.path = Path(temp.name)/"test.step"
        gmsh.initialize([], readConfigFiles=False, interruptible=False)
        try:
            gmsh.option.setNumber("General.Terminal", 0)
            gmsh.model.occ.addCylinder(0, 0, 0, 0, 0, 10, 5)
            gmsh.model.occ.synchronize()
            gmsh.write(str(self.path))
        finally:
            gmsh.finalize()
        faces = sorted(cad.prepare(self.path)["faces"].values(), key=lambda f: f["center_mm"][2])
        self.groups = dict(zip(("base", "wall", "end"), [[f] for f in faces]))

    def test_guard(self):
        self.groups["wall"][0]["area_mm2"] += 1
        with self.assertRaisesRegex(ValueError, "review wall"):
            cad.prepare(self.path, groups=self.groups, size_mm=3)
        self.assertFalse(gmsh.isInitialized())

    def test_conduction_and_force(self):
        out = cad.solve(self.path, geometry=dict(groups=self.groups, size_mm=2),
                        source="synthetic", material=dict(E_Pa=1e10, nu=.25, alpha_per_K=1e-5),
                        fixed_axes=dict(base=[0,1,2]), fixed_K=dict(base=300), reference_K=300,
                        conductivity_W_mK=100, datum="base", observe=["wall", "end"],
                        power_W=dict(end=1), pressure_Pa=dict(end=1e4))
        r = out["result"]
        audit = out["case"]["metadata"]["cad"]
        self.assertAlmostEqual(audit["volume_mm3"], 250*np.pi)
        area = audit["patches"]["end"]["area_m2"]
        self.assertAlmostEqual(sum(r["applied_power_W"]), 1.)
        self.assertAlmostEqual(r["balance_W"], 0.)
        self.assertAlmostEqual(np.sum(r["structure"]["reaction_N"], axis=0)[2], area*1e4)
        # Polygonal cylinder approximates the continuum axial thermal resistance.
        self.assertAlmostEqual(max(r["temperature_K"])-300, .01/(100*area), delta=.05)
        wall = out["surfaces"]["wall"]
        row = wall["history"][0]
        x = np.array(wall["points_m"])
        np.testing.assert_allclose((x+row["residual_m"]) @ np.transpose(row["rotation"])
                                   + row["translation_m"], x+row["displacement_m"], atol=1e-14)
        self.assertEqual(solve(out["case"]), r)

        packet = dict(schema="os-mech/observation/1", observation_id="known",
                      units="mm", coordinates="world", winding="ccw_outward",
                      instances=[dict(id=None, vertices_mm=(1000*x).tolist(),
                                      triangles=wall["triangles"],
                                      triangle_faces=[0]*len(wall["triangles"]))])
        options = dict(instance=None, face=0, observation_id="known",
                       tolerance_m=1e-10, max_angle_deg=5)
        mapped = cad.return_face(out, "wall", packet, **options)
        self.assertTrue(mapped["complete"])
        vertices = mapped["render"]["objects"][0]["vertices"]
        np.testing.assert_allclose(vertices, 1000*(x+row["displacement_m"]), atol=1e-10)
        packet["instances"][0]["triangles"] = [tri[::-1] for tri in wall["triangles"]]
        reversed_face = cad.return_face(out, "wall", packet, **options)
        self.assertFalse(reversed_face["complete"])
        self.assertIsNone(reversed_face["optics"])
        self.assertIsNone(reversed_face["render"])
        packet["observation_id"] = "other"
        with self.assertRaisesRegex(ValueError, "observation"):
            cad.return_face(out, "wall", packet, **options)

    def test_pulse_return_and_binding(self):
        import json
        prepared = cad.prepare(self.path, groups=self.groups, size_mm=3)
        mesh = cad.gmsh.read(**prepared["mesh"])
        part = dict(id="probe", design_id="cylinder", vertices_mm=(1000*np.array(mesh["nodes_m"])).tolist(),
                    triangles=mesh["faces"]["end"], triangle_faces=[0]*len(mesh["faces"]["end"]))
        packet = dict(schema="os-mech/observation/1", observation_id="cycle",
                      units="mm", coordinates="world", winding="ccw_outward", instances=[part])
        binding = cad.bind(self.path, packet, instance="probe")
        job = dict(geometry=dict(groups=self.groups, size_mm=3), source="synthetic",
                   material=dict(E_Pa=1e10, nu=.25, alpha_per_K=1e-5),
                   fixed_axes=dict(base=[0,1,2]), fixed_K={}, reference_K=300,
                   conductivity_W_mK=100, datum="base", observe=["end"], power_W=dict(end=2),
                   transient=dict(times_s=[0, .5, 1], initial_K=300, capacity_J_m3K=2e6,
                                  power_scale=dict(end=[1, 0]), snapshot_indices=[0, 2]))
        out = cad.solve(self.path, binding=binding, **job)
        r = out["result"]
        volume = prepared["audit"]["mesh_volume_m3"]
        rise = np.average(np.subtract(r["temperature_K"], 300), weights=r["capacity_J_K"])
        self.assertAlmostEqual(rise, 1/(2e6*volume))
        for row, joules in zip(r["intervals"], [1, 0]):
            self.assertAlmostEqual(row["stored_J"], joules)
        self.assertEqual(solve(json.loads(json.dumps(out["case"]))), r)
        args = dict(instance="probe", face=0, observation_id="cycle", tolerance_m=1e-9, max_angle_deg=5)
        returned = cad.return_face(out, "end", packet, index=1, **args)
        self.assertTrue(returned["complete"])
        self.assertEqual(returned["time_s"], 1)
        self.assertGreater(min(returned["mapping"]["temperature_K"]), 300)
        part["design_id"] = "other"
        with self.assertRaisesRegex(ValueError, "binding"):
            cad.return_face(out, "end", packet, **args)
        with self.assertRaisesRegex(ValueError, "STEP"):
            cad.solve(self.path, binding=dict(binding, step_sha256="bad"), **job)

    def test_instances(self):
        gmsh.initialize([], readConfigFiles=False, interruptible=False)
        try:
            gmsh.option.setNumber("General.Terminal", 0)
            gmsh.model.occ.addBox(0, 0, 0, 4, 4, 4)
            gmsh.model.occ.synchronize()
            gmsh.write(str(self.path))
        finally:
            gmsh.finalize()
        walls = sorted(cad.prepare(self.path)["faces"].values(), key=lambda f: f["center_mm"][2])
        groups = dict(bottom=[walls[0]], top=[walls[-1]])
        bodies = {}
        for name, base, z in [("a", "bottom", 0), ("b", "top", .004)]:
            placement = dict(local_frame="cube", axes=np.eye(3).tolist(), origin_m=[0,0,z])
            bodies[name] = dict(step=self.path, geometry=dict(groups=groups, size_mm=2, placement=placement),
                                region=name, fixed_axes={base: [0,1,2]})
        job = dict(frame="bench", instances=bodies,
                   materials=dict(a=dict(E_Pa=1e9, nu=0), b=dict(E_Pa=2e9, nu=0)),
                   pairs=[dict(a=["a","top"], b=["b","bottom"], kn_Pa_m=1e11, kt_Pa_m=1e10,
                               preload_Pa=1e4, mu=.3, slope_W_KN=.01, background_W_m2K=100)],
                   thermal=dict(conductivity_W_mK=dict(a=10,b=20), reference_K=300,
                                times_s=[0, .1, .2], initial_K=dict(a=300,b=300),
                                capacity_J_m3K=dict(a=2e6,b=3e6)),
                   stages=[dict(heaters=[dict(face=["b","top"], power_W=1)]), {}],
                   observations=dict(joint=dict(face=["b","bottom"], datum=["a","bottom"])))
        out = cad.assemble(**job)
        obs = out["observations"]["joint"]
        self.assertAlmostEqual(obs["centroid_m"][2], .004)
        self.assertEqual(len(obs["history"]), 2)
        result = out["result"]
        cap = result["capacity_J_K"]
        self.assertAlmostEqual(sum(cap), .004**3*5e6)
        final = result["history"][-1]["temperature_K"]
        self.assertAlmostEqual(np.dot(cap, np.subtract(final,300)), .1)
        self.assertGreater(max(final[:out["case"]["metadata"]["bodies"]["b"]["node_offset"]]), 300)
        self.assertEqual(solve(out["case"]), result)
        packet = dict(schema="os-mech/observation/1", observation_id="hot",
                      units="mm", coordinates="world", winding="ccw_outward",
                      instances=[dict(id="cap", vertices_mm=(1000*np.array(obs["points_m"])).tolist(),
                                      triangles=obs["triangles"], triangle_faces=[3]*len(obs["triangles"]))])
        mapped = cad.return_face(out, "joint", packet, index=1, instance="cap", face=3,
                                 observation_id="hot", tolerance_m=1e-9, max_angle_deg=10)
        self.assertTrue(mapped["complete"])
        self.assertAlmostEqual(mapped["time_s"], .2)
        self.assertEqual(mapped["step_sha256"], out["case"]["metadata"]["cad_instances"]["b"]["step_sha256"])

        def lamp(body):
            return dict(face=[body,"top"], lower_m=[-.01]*3, upper_m=[.01]*3,
                        ray_direction=[0,0,-1], irradiance_W_m2=62500)
        job["stages"][0]["windows"] = dict(clear=lamp("b"), hidden=lamp("a"))
        job["stages"][1].update(windows=dict(edge=dict(lamp("b"), upper_m=[.004,.01,.01]),
                                             swept=dict(lamp("b"), upper_m=[.004,.01,.01], sweep_intervals=1)),
                                moves=[dict(face=["b","top"], translation_m=[1e-5,0,0])])
        lit = cad.assemble(**job)
        first = lit["result"]["history"][0]
        self.assertAlmostEqual(first["windows"]["clear"]["power_W"], 1.)
        self.assertAlmostEqual(first["windows"]["hidden"]["power_W"], 0.)
        self.assertAlmostEqual(first["input_J"], .2)
        self.assertAlmostEqual(first["imbalance_J"], 0.)
        self.assertAlmostEqual(lit["result"]["history"][1]["windows"]["edge"]["power_W"], .9975)
        second = lit["result"]["history"][1]
        self.assertAlmostEqual(second["windows"]["swept"]["power_W"], .99875)
        self.assertAlmostEqual(second["stored_J"], .1*(.9975+.99875))
        self.assertEqual(solve(lit["case"]), lit["result"])
        groups = dict(joint=dict(instance="cap", face=3))
        options = dict(observation_id="hot", tolerance_m=1e-9, max_angle_deg=10)
        series = cad.return_history(lit, packet, groups, **options)
        self.assertTrue(series["complete"])
        self.assertEqual(series["history"][1]["faces"]["joint"]["time_s"], .2)
        self.assertAlmostEqual(series["history"][1]["windows"]["edge"]["power_W"], .9975)
        lit["observations"]["joint"]["history"][0]["time_s"] = .09
        with self.assertRaisesRegex(ValueError, "clocks"):
            cad.return_history(lit, packet, groups, **options)

    def test_local_heater(self):
        bounds = dict(lower_m=[-.01, -.01, .003], upper_m=[.01, .01, .007])
        out = cad.solve(self.path, geometry=dict(groups=self.groups, size_mm=2),
                        source="synthetic", material=dict(E_Pa=1e10, nu=.25, alpha_per_K=1e-5),
                        fixed_axes=dict(base=[0,1,2]), fixed_K=dict(base=300), reference_K=300,
                        conductivity_W_mK=100, datum="base", observe=["wall"],
                        windows=dict(band=dict(group="wall", power_W=3, **bounds)))
        band = out["case"]["metadata"]["windows"]["band"]
        projection = out["result"]["additional_projections"]["band"]
        self.assertAlmostEqual(projection["total_W"], 3)
        self.assertAlmostEqual(projection["moment_W_m"][2], .015, delta=.0001)
        self.assertAlmostEqual(band["area_m2"], 2*np.pi*.005*.004, delta=3e-6)
        self.assertAlmostEqual(out["result"]["balance_W"], 0)
        points = [[0,0,0],[1,0,0],[0,1,0]]
        cut = cad.window(points, [[0,1,2]], [0,0,-1], [.25,.25,1])
        np.testing.assert_allclose(cut["nodal_area_m2"], np.array([.75,.125,.125])/16)
        with self.assertRaisesRegex(ValueError, "misses"):
            cad.window(points, [[0,1,2]], [0,0,1], [1,1,2])

    def test_single_file_assembly(self):
        gmsh.initialize([], readConfigFiles=False, interruptible=False)
        try:
            gmsh.option.setNumber("General.Terminal", 0)
            for z in (0, 4):
                gmsh.model.occ.addBox(0, 0, z, 4, 4, 4)
            gmsh.model.occ.synchronize()
            gmsh.write(str(self.path))
        finally:
            gmsh.finalize()
        catalog = cad.prepare(self.path)
        self.assertEqual(len(catalog["solids"]), 2)
        low, high = sorted(catalog["solids"], key=lambda row: row["solid"]["center_mm"][2])
        walls = sorted(high["faces"].values(), key=lambda f: f["center_mm"][2])
        groups = dict(bottom=[walls[0]], top=[walls[-1]])
        with self.assertRaisesRegex(ValueError, "select a solid"):
            cad.prepare(self.path, groups=groups, size_mm=2)
        with self.assertRaisesRegex(ValueError, "signature"):
            cad.prepare(self.path, solid=dict(high["solid"], label="stale"))
        selected = cad.prepare(self.path, solid=high["solid"], groups=groups, size_mm=2)
        self.assertAlmostEqual(selected["audit"]["mesh_volume_m3"], .004**3, places=14)
        self.assertAlmostEqual(min(x[2] for x in cad.gmsh.read(**selected["mesh"])["nodes_m"]), .004)
        packet = dict(observation_id="x", instances=[dict(id="probe")])
        wrong = cad.bind(self.path, packet, instance="probe", solid=low["solid"])
        with self.assertRaisesRegex(ValueError, "STEP"):
            cad.assemble(frame="bench", instances=dict(cap=dict(
                step=self.path, geometry=dict(solid=high["solid"], groups=groups, size_mm=2),
                region="cap", fixed_axes={}, binding=wrong)), materials=dict(cap={}))

    def test_pose_check(self):
        entry = dict(id="cap", frame={}, part="pad", instance_path=["cap"])
        report = dict(schema="os-mech/assembly-report/1", units="mm", assembly_id="stack",
                      pose_id="placed", instances=[entry])
        packet = dict(report, observation_id="test")
        args = dict(instance="cap", report=report, solid=dict(label="Shapes/cap/pad"))
        self.assertEqual(cad.bind(self.path, packet, **args)["instance_path"], ["cap"])
        with self.assertRaisesRegex(ValueError, "pose"):
            cad.bind(self.path, dict(packet, pose_id="moved"), **args)
        args["solid"]["label"] = "Shapes/base/pad"
        with self.assertRaisesRegex(ValueError, "label"):
            cad.bind(self.path, packet, **args)

    def test_projected_heater(self):
        out = cad.solve(self.path, geometry=dict(groups=self.groups, size_mm=3),
                        source="synthetic", material=dict(E_Pa=1e10, nu=.25, alpha_per_K=1e-5),
                        fixed_axes=dict(base=[0,1,2]), fixed_K=dict(base=300), reference_K=300,
                        conductivity_W_mK=100, datum="base", observe=["wall"],
                        windows=dict(strip=dict(group="wall", irradiance_W_m2=5e4, ray_direction=[-1,0,0],
                                                lower_m=[-.01,-.01,.003], upper_m=[.01,.01,.007])))
        strip = out["case"]["metadata"]["windows"]["strip"]
        self.assertAlmostEqual(strip["projected_area_m2"], .01*.004, delta=1e-6)
        self.assertAlmostEqual(strip["projected_centroid_m"][0], np.pi*.005/4, delta=.0001)
        projection = out["result"]["additional_projections"]["strip"]
        self.assertAlmostEqual(projection["total_W"], 5e4*strip["projected_area_m2"])
        self.assertAlmostEqual(projection["total_W"], 2, delta=.05)
        np.testing.assert_allclose(projection["moment_W_m"],
                                   strip["power_W"]*np.array(strip["projected_centroid_m"]))


class Shadows(unittest.TestCase):
    def test_overlap_and_depth(self):
        # Two identical shadows in front, one full triangle behind.
        nodes = [[0,0,0],[1,0,0],[0,1,0],[0,0,1],[.5,0,1],[0,.5,1],
                 [0,0,-1],[1,0,-1],[0,1,-1]]
        faces = [[0,1,2]]
        blockers = faces+[[3,4,5],[5,4,3],[6,7,8]]
        row = cad.window(nodes, faces, [-1,-1,-.1], [2,2,.1],
                         ray_direction=[0,0,-2], opaque_faces=blockers)
        self.assertAlmostEqual(row["projected_area_m2"], 3/8)
        np.testing.assert_allclose(row["nodal_area_m2"][:3], np.array([4,7,7])/48)
        with self.assertRaisesRegex(ValueError, "misses"):
            cad.window(nodes, faces, [-1]*3, [2]*3, ray_direction=[0,0,1])

    def test_crossing_shadow(self):
        # Occluder height x-1/2 is upstream only for x > 1/2.
        nodes = [[0,0,0],[1,0,0],[0,1,0],[0,0,-.5],[1,0,.5],[0,1,-.5]]
        row = cad.window(nodes, [[0,1,2]], [-1]*3, [2]*3, ray_direction=[0,0,-1],
                         opaque_faces=[[3,4,5]])
        self.assertAlmostEqual(row["projected_area_m2"], 3/8)
        np.testing.assert_allclose(row["projected_centroid_m"], [2/9,7/18,0])
