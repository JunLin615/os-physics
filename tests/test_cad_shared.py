import json
from pathlib import Path
import tempfile
import unittest

import numpy as np

from os_physics import cad, cad_shared, gmsh

try:
    import gmsh as kernel
except (ImportError,OSError):
    kernel = None


@unittest.skipUnless(kernel,"optional Gmsh STEP importer")
class Shared(unittest.TestCase):
    def geometry(self, overlap=False, height=4):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        path = Path(folder.name)/"bearing.step"
        kernel.initialize([],readConfigFiles=False,interruptible=False)
        try:
            kernel.option.setNumber("General.Terminal",0)
            occ = kernel.model.occ
            core = occ.addCylinder(0,0,0,0,0,height,2)
            sleeve = occ.addCylinder(0,0,0,0,0,height,3)
            if not overlap:
                occ.cut([(3,sleeve)],[(3,core)],removeTool=False)
            occ.synchronize()
            kernel.write(str(path))
        finally:
            kernel.finalize()
        rows = sorted(cad.prepare(path)["solids"],key=lambda r:r["solid"]["volume_mm3"])
        return path,dict(core=rows[0]["solid"],sleeve=rows[1]["solid"])

    def test_cylinder(self):
        path,bodies = self.geometry()
        for axis,cut,areas in (("z",1,[4*np.pi,12*np.pi]),("x",0,[8*np.pi]*2)):
            result = cad_shared.prepare(path,frame="fixture",bodies=bodies,
                                        size_mm=1,axis=axis,cuts_mm=[cut])
            state = json.loads(json.dumps(result,allow_nan=False))
            parts = {k:gmsh.read(**v["mesh"]) for k,v in state["bodies"].items()}
            pairs = [(k,p) for k,p in state["patches"].items() if len(p["bodies"])==2]
            self.assertEqual(len(pairs),2)
            for (key,row),area in zip(pairs,areas):
                self.assertAlmostEqual(row["cad_m2"]*1e6,area)
                left,right = (parts[k] for k in row["bodies"])
                self.assertEqual(row["mesh_m2"],left["patches"][key]["area_m2"])
                self.assertAlmostEqual(row["mesh_m2"],right["patches"][key]["area_m2"])
                self.assertEqual(len(row["node_pairs"]),len(left["node_sets"][key]))
                for i,j in row["node_pairs"]:
                    self.assertEqual(left["nodes_m"][i],right["nodes_m"][j])
                a,b = (s["patches"][key]["outward_area_m2"] for s in (left,right))
                np.testing.assert_allclose(np.add(a,b),0.,atol=1e-17)

    def test_overlap(self):
        path,bodies = self.geometry(True)
        with self.assertRaisesRegex(ValueError,"overlapping"):
            cad_shared.prepare(path,frame="fixture",bodies=bodies,size_mm=1)

    def test_follower(self):
        from os_physics.follower_solid import solve

        path, names = self.geometry()
        geometry = cad_shared.prepare(path, frame="fixture", bodies=names,
                                      size_mm=1, cuts_mm=[1])
        bodies = {}
        for name, initial in (("core", 310.), ("sleeve", 300.)):
            skin = [k for k,p in geometry["patches"].items() if len(p["bodies"]) == 2]
            support, = [k for k,p in geometry["patches"].items()
                        if p["bodies"] == [name] and p["band"] == 0]
            bodies[name] = dict(skin=skin, fixed_axes={support:[0,1,2]},
                                material=dict(E_Pa=1e9, nu=.25, alpha_per_K=1e-5),
                                initial_K=initial, reference_K=300.,
                                capacity_J_m3K=1e6, conductivity_W_mK=20.)
        pair = dict(source="core", target="sleeve", kn_Pa_m=1e10,
                    search_m=1e-5, h_W_m2K=100., slope_W_KN=.001)
        step = dict(dt_s=.1, loads=dict(core=dict(translation_m=[1e-6,0,0])))
        row, = solve(geometry=geometry, bodies=bodies, pairs=[pair], steps=[step])["history"]
        contact = row["contact"]
        core = contact["bodies"]["core"]
        self.assertLess(core["force_N"][0], 0.)
        self.assertLess(core["heat_W"], 0.)
        self.assertGreater(contact["closed_m2"], 0.)
        self.assertLess(contact["closed_m2"], 16*np.pi*1e-6)
        self.assertAlmostEqual(sum(b["stored_J"] for b in row["bodies"].values()), 0.)
        np.testing.assert_allclose(contact["residual"]["moment_Nm"], 0., atol=1e-14)

    def test_named_ports(self):
        from os_physics.follower_solid import solve

        path, names = self.geometry()
        spec = dict(frame="fixture", bodies=names)
        probe = cad_shared.prepare(path, size_mm=1, **spec)
        ports = {}
        for patch in probe["patches"].values():
            for face in patch["faces"]:
                owners = patch["bodies"]
                if len(owners)==2:
                    label = "contact"
                elif face["surface"]=="Plane":
                    label = owners[0]+("_hold" if face["center_mm"][2]<2 else "_load")
                else:
                    continue
                ports[label] = dict(bodies=owners, band=0, faces=[face],
                                    tolerance_mm=1e-6, tolerance_mm2=1e-6)
        result = cad_shared.prepare(path, size_mm=.7, ports=ports, **spec)
        self.assertEqual(result["patches"]["contact"]["bodies"], ["core","sleeve"])
        bodies = {}
        for name in names:
            caps = result["bodies"][name]["patches"]
            self.assertLess(caps[name+"_hold"]["outward_area_m2"][2], 0.)
            self.assertGreater(caps[name+"_load"]["outward_area_m2"][2], 0.)
            bodies[name] = dict(skin=["contact"], fixed_axes={name+"_hold":[0,1,2]},
                                material=dict(E_Pa=1e9, nu=0.), initial_K=300.,
                                reference_K=300., capacity_J_m3K=1e6, conductivity_W_mK=10.)
        loads = dict(core=dict(translation_m=[0,0,1e-6], forces_N={"core_load":[0,0,-1.]},
                               heaters_W={"core_load":.01}))
        pair = dict(source="core", target="sleeve", kn_Pa_m=1e10,
                    search_m=1e-5, h_W_m2K=0.)
        row, = solve(geometry=result, bodies=bodies, pairs=[pair],
                     steps=[dict(dt_s=1., loads=loads)])["history"]
        self.assertAlmostEqual(sum(b["stored_J"] for b in row["bodies"].values()), .01)
        self.assertAlmostEqual(sum(r[2] for b in row["bodies"].values()
                                   for r in b["reaction_N"]), 1., places=5)
        with self.assertRaisesRegex(ValueError, "reused"):
            cad_shared.prepare(path, size_mm=1, ports=dict(ports, copy=ports["contact"]), **spec)
        ports["core_hold"]["tolerance_mm"] = 5
        with self.assertRaisesRegex(ValueError, "matched 2"):
            cad_shared.prepare(path, size_mm=1, ports=ports, **spec)
        ports["core_hold"]["faces"][0]["area_mm2"] += 1
        with self.assertRaisesRegex(ValueError, "matched 0"):
            cad_shared.prepare(path, size_mm=1, ports=ports, **spec)

    def test_audit(self):
        def build(height, size):
            path, names = self.geometry(height=height)
            spec = dict(frame="fixture", bodies=names, size_mm=size)
            probe = cad_shared.prepare(path, **spec)
            ports = {}
            for patch in probe["patches"].values():
                if patch["bodies"] != ["core"]:
                    continue
                for face in patch["faces"]:
                    label = "tip" if face["center_mm"][2]>0 else "base"
                    ports[label] = dict(bodies=["core"], band=0, faces=[face],
                                        tolerance_mm=1e-6, tolerance_mm2=1e-6)
            return cad_shared.prepare(path, ports=ports, **spec)

        old, refined, longer = build(4,1), build(4,.65), build(5,.65)
        bindings = dict(load=dict(body="core", before="tip", after="tip",
                                  force_N=[1,0,0], power_W=2.),
                        clamp=dict(body="core", before="base", after="base"))
        def review(new):
            return cad_shared.audit(old, new, bindings=bindings,
                                    distance_m=.0001, min_cosine=.99)["bindings"]
        rows = review(refined)
        for side in ("forward", "reverse"):
            self.assertEqual(rows["load"][side]["unmatched_m2"], 0.)
        changed = review(longer)
        json.dumps(changed, allow_nan=False)
        self.assertEqual(changed["clamp"]["forward"]["unmatched_m2"], 0.)
        load = changed["load"]
        self.assertAlmostEqual(load["forward"]["unmatched_m2"], load["before"]["mesh_m2"])
        self.assertAlmostEqual(load["moment_change_Nm"][1], .001)
        self.assertAlmostEqual(load["after"]["flux_W_m2"]*load["after"]["mesh_m2"], 2.)
        bindings["load"]["after"] = "patch_0"
        with self.assertRaisesRegex(ValueError, "named CAD"):
            review(longer)

    def test_bonded(self):
        folder = tempfile.TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        path = Path(folder.name)/"layers.step"
        kernel.initialize([],readConfigFiles=False,interruptible=False)
        try:
            kernel.option.setNumber("General.Terminal",0)
            occ = kernel.model.occ
            for z in (0,1):
                occ.addBox(0,0,z,1,1,1)
            occ.synchronize()
            kernel.write(str(path))
        finally:
            kernel.finalize()
        names = {("base" if v["solid"]["center_mm"][2] < 1 else "cap"):v["solid"]
                 for v in cad.prepare(path)["solids"]}
        spec = dict(frame="fixture", bodies=names)
        raw = cad_shared.prepare(path, size_mm=2, min_size_mm=2, **spec)
        ports = {}
        for k, p in raw["patches"].items():
            if len(p["bodies"]) == 2:
                continue
            for face in p["faces"]:
                if abs(face["center_mm"][2]-1) > .99:
                    ports[p["bodies"][0]+"_end"] = dict(bodies=p["bodies"], band=0,
                        faces=[face], tolerance_mm=1e-6, tolerance_mm2=1e-6)
        def build(size):
            g = cad_shared.prepare(path, size_mm=size, min_size_mm=size, ports=ports, **spec)
            keys = [k for k,p in g["patches"].items() if len(p["bodies"]) == 2]
            return cad_shared.bonded(g, regions=dict(base="A",cap="B"),
                                     interfaces=keys, ports=list(ports))
        old, new = build(2), build(.8)
        self.assertNotEqual(len(old["nodes_m"]),len(new["nodes_m"]))
        xyz = np.array(old["nodes_m"])
        spec = dict(temperature_K=300+xyz[:,1]*1e4, displacement_m=xyz*1e-4,
                    capacity_J_m3K=dict(A=1e6,B=2e6), reference_K=300.)
        r = cad_shared.transfer(old, new, **spec)
        json.dumps(r, allow_nan=False)
        self.assertAlmostEqual(r["before_J"], .015)
        self.assertAlmostEqual(r["after_J"], .015)
        self.assertAlmostEqual(r["bodies"]["cap"]["assembled_J"], .01)
        self.assertAlmostEqual(r["patches"]["base_end"]["target_m2"], 1e-6)
        np.testing.assert_allclose(r["displacement_m"], np.array(new["nodes_m"])*1e-4, atol=1e-16)
        from os_physics import solid
        case = cad_shared.solid_input(new, materials=dict(
            A=dict(E_Pa=1e9, nu=.2, alpha_per_K=1e-5),
            B=dict(E_Pa=2e9, nu=.25, alpha_per_K=2e-5)),
            fixed_axes={"base_end":[0,1,2]}, forces_N={"cap_end":[0,0,-1.]},
            temperature_K=r["initial_K"], reference_K=300.)
        result = solid.solve(**case)
        np.testing.assert_allclose(np.sum(result["reaction_N"],axis=0), [0,0,1], atol=1e-10)
        # Synthetic machining and filling in a fixed frame, on two distinct partitions.
        nodes = np.array(new["nodes_m"])+[.00025,0,0]
        thermal = {k:v for k,v in spec.items() if k!="displacement_m"}
        edit = cad_shared.reshape(old, dict(new,nodes_m=nodes.tolist()),
                                  added_K=dict(base=300.,cap=305.), **thermal)
        self.assertAlmostEqual(edit["removed_J"], .00375)
        self.assertAlmostEqual(edit["added_J"], .0025)
        self.assertAlmostEqual(edit["after_J"], .01375)
        self.assertAlmostEqual(edit["bodies"]["cap"]["retained_m3"]*1e9, .75)
        self.assertAlmostEqual(edit["assembly_change_J"], 0.)
        new["regions"]["base"] = "B"
        with self.assertRaisesRegex(ValueError, "materials"):
            cad_shared.transfer(old,new,**spec)
