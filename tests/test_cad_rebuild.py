import json
from pathlib import Path
import tempfile
import unittest

import numpy as np
from os_physics import cad, cad_rebuild

try:
    import gmsh
except (ImportError, OSError):
    gmsh = None


@unittest.skipUnless(gmsh, "optional Gmsh STEP importer")
class Rebuild(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.path = Path(temp.name)/"part.step"
        self.box(4, 4)
        self.old = cad.prepare(self.path, groups=self.groups(), size_mm=3)

    def box(self, width, height):
        gmsh.initialize([], readConfigFiles=False, interruptible=False)
        try:
            gmsh.option.setNumber("General.Terminal", 0)
            gmsh.model.occ.addBox(0, 0, 0, width, 4, height)
            gmsh.model.occ.synchronize()
            gmsh.write(str(self.path))
        finally:
            gmsh.finalize()

    def groups(self):
        faces = sorted(cad.prepare(self.path)["faces"].values(), key=lambda f: f["center_mm"][2])
        return dict(clamp=[faces[0]], port=[faces[-1]])

    def test_rebuild(self):
        self.box(4, 6)
        self.assertFalse(cad_rebuild.rebind(self.old, self.path)["within"])
        options = dict(translation_m=dict(port=[0, 0, .002]), size_mm=1)
        swapped = self.groups()
        swapped["clamp"], swapped["port"] = swapped["port"], swapped["clamp"]
        wrong = cad_rebuild.rebind(self.old, self.path, proposed_groups=swapped, **options)
        self.assertIsNone(wrong["geometry"])
        self.assertFalse(wrong["roles"]["clamp"]["agrees"])
        row = cad_rebuild.rebind(self.old, self.path, **options)
        self.assertNotEqual(row["reference_sha256"], row["rebuilt_sha256"])
        self.assertAlmostEqual(row["roles"]["port"]["coverage"]["common_m2"], 16e-6)
        geometry = json.loads(json.dumps(row, allow_nan=False))["geometry"]
        out = cad.solve(self.path, geometry=geometry, source="synthetic",
                        material=dict(E_Pa=1e10, nu=.25, alpha_per_K=1e-5),
                        fixed_axes=dict(clamp=[0,1,2]), fixed_K=dict(clamp=300),
                        reference_K=300, conductivity_W_mK=100, datum="clamp",
                        observe=["port"], power_W=dict(port=1), pressure_Pa=dict(port=1e4))
        r = out["result"]
        self.assertAlmostEqual(max(r["temperature_K"]), 303.75)
        self.assertAlmostEqual(np.sum(r["structure"]["reaction_N"], axis=0)[2], .16)

    def test_coverage(self):
        for width, field in [(5, "rebuilt_only_m2"), (3, "reference_only_m2")]:
            self.box(width, 4)
            row = cad_rebuild.rebind(self.old, self.path)
            self.assertIsNone(row["geometry"])
            self.assertAlmostEqual(row["roles"]["port"]["coverage"][field], 4e-6)

    def test_expected(self):
        old = cad.prepare(self.path, groups=dict(self.groups(), side=[
            next(face for face in cad.prepare(self.path)["faces"].values()
                 if face["center_mm"][0] == 4)]), size_mm=3)
        # A stale bench anchor must not silently move with the part.
        old["mesh"]["expected"] = dict(port=dict(centroid_m=[.002, .002, .004],
                                                area_m2=16e-6, tolerance_m=1e-9,
                                                tolerance_m2=1e-12))
        shifted = cad_rebuild.rebind(old, self.path,
            placement=dict(local_frame="part", axes=np.eye(3).tolist(), origin_m=[0, 0, .001]),
            translation_m={role: [0, 0, .001] for role in old["audit"]["groups"]})
        self.assertIsNone(shifted["geometry"])
        self.assertIn("expected", shifted["roles"]["port"]["reason"])

    def test_reviewed_batch(self):
        self.box(4, 6)
        axes = [[0, 0, -1], [0, 1, 0], [1, 0, 0]]
        registration = dict(placement=dict(local_frame="stock", axes=axes, origin_m=[.01, 0, 0]),
                            rotation_axes=dict(clamp=axes, port=axes),
                            translation_m=dict(clamp=[.01, 0, 0], port=[.012, 0, 0]))
        base = dict(source="synthetic", material=dict(E_Pa=1e10, nu=.25, alpha_per_K=1e-5),
                    fixed_axes=dict(clamp=[0, 1, 2]), fixed_K=dict(clamp=300), reference_K=300,
                    conductivity_W_mK=100, datum="clamp", observe=["port"])
        jobs = dict(warm=dict(base, power_W=dict(port=1), pressure_Pa=dict(port=1e4)),
                    hot=dict(base, power_W=dict(port=2), traction_Pa=dict(port=[0, 0, 1e4])))
        packet = cad_rebuild.review(self.old, self.path, jobs, **registration)
        approved = packet["sha256"]
        np.testing.assert_allclose(packet["cases"]["warm"]["surface_force_N"]["port"],
                                   [-.16, 0, 0], atol=1e-12)
        result = cad_rebuild.batch(self.path, json.loads(json.dumps(packet)), approved_sha256=approved)
        self.assertTrue(result["complete"])
        for key, peak, force in [("warm", 303.75, [.16, 0, 0]), ("hot", 307.5, [0, 0, -.16])]:
            row = result["cases"][key]["output"]["result"]
            self.assertAlmostEqual(max(row["temperature_K"]), peak)
            np.testing.assert_allclose(np.sum(row["structure"]["reaction_N"], axis=0),
                                       force, atol=1e-10)
        with self.assertRaisesRegex(ValueError, "approval"):
            cad_rebuild.batch(self.path, packet, approved_sha256="stale")
        self.box(4, 7)
        with self.assertRaisesRegex(ValueError, "STEP changed"):
            cad_rebuild.batch(self.path, packet, approved_sha256=approved)
        packet["cases"]["warm"]["resolved"]["case"]["reference_K"] = 301
        with self.assertRaisesRegex(ValueError, "approval"):
            cad_rebuild.batch(self.path, packet, approved_sha256=approved)

    def test_reflection(self):
        with self.assertRaisesRegex(ValueError, "right-handed"):
            cad_rebuild.rebind(self.old, self.path, rotation_axes=dict(port=-np.eye(3)))

    def test_shared(self):
        base = dict(source="synthetic", material=dict(E_Pa=1e10, nu=.25, alpha_per_K=1e-5),
                    fixed_axes=dict(clamp=[0,1,2]), fixed_K=dict(clamp=300), reference_K=300,
                    conductivity_W_mK=100, datum="clamp", observe=["port"])
        jobs = {str(i):dict(base,power_W=dict(port=i)) for i in (1,2)}
        packet = cad_rebuild.review(self.old,self.path,jobs,shared_mesh=True)
        approved = packet["sha256"]
        result = cad_rebuild.batch(self.path,packet,approved_sha256=approved)
        self.assertTrue(result["complete"])
        for k in jobs:
            self.assertNotIn("nodes_m",result["cases"][k]["output"]["case"]["structure"])
            output = cad_rebuild.expand(json.loads(json.dumps(result)),k)
            self.assertEqual(output["faces"],packet["mesh"]["faces"])
            self.assertAlmostEqual(max(output["result"]["temperature_K"]),300+2.5*int(k))
            self.assertEqual(output["case"]["structure"]["nodes_m"],result["mesh"]["structure"]["nodes_m"])
        packet["mesh"]["structure"]["nodes_m"][0][0] += .001
        with self.assertRaisesRegex(ValueError,"approval"):
            cad_rebuild.batch(self.path,packet,approved_sha256=approved)

    def test_cylinder(self):
        gmsh.initialize([],readConfigFiles=False,interruptible=False)
        try:
            gmsh.option.setNumber("General.Terminal",0)
            gmsh.model.occ.addCylinder(0,0,0,0,0,6,2)
            gmsh.model.occ.synchronize()
            gmsh.write(str(self.path))
        finally:
            gmsh.finalize()
        wall = [f for f in cad.prepare(self.path)["faces"].values() if f["type"]=="Cylinder"]
        old = cad.prepare(self.path,groups=dict(wall=wall),size_mm=1.5)
        cylinder = dict(axis_m=[[0,0,0],[0,0,.006]],radius_m=.002,side="outer")
        job = dict(source="synthetic", material=dict(E_Pa=1e10,nu=.25,alpha_per_K=0),
                   fixed_axes=dict(wall=[0,1,2]),fixed_K={},reference_K=300,
                   conductivity_W_mK=100,datum="wall",observe=["wall"],
                   power_W=dict(wall=1),pressure_Pa=dict(wall=1e4),
                   baths=dict(wall=dict(bath_K=300,h_W_m2K=1000)))
        packet = cad_rebuild.review(old,self.path,dict(test=job,bad=dict(job,baths=dict(wall={}))),shared_mesh=True,
                                    cylinders=dict(wall=cylinder),size_mm=.65)
        row = packet["audit"]["roles"]["wall"]
        self.assertTrue(row["within"],row)
        self.assertAlmostEqual(row["coverage"]["chart_m2"],24e-6*np.pi)
        result = cad_rebuild.batch(self.path,packet,approved_sha256=packet["sha256"])
        self.assertEqual(result["cases"]["bad"]["kind"],"KeyError")
        out = cad_rebuild.expand(result,"test")
        area = out["case"]["metadata"]["patches"]["wall"]["area_m2"]
        np.testing.assert_allclose(out["result"]["temperature_K"],300+.001/area)
        for bad in (dict(cylinder,side="bore"),dict(cylinder,radius_m=.003),
                    dict(cylinder,axis_m=[[0,0,0],[0,0,.007]])):
            self.assertFalse(cad_rebuild.rebind(old,self.path,cylinders=dict(wall=bad))["within"])

    def test_partition_loads(self):
        job = dict(source="synthetic", material=dict(E_Pa=1e10, nu=.25, alpha_per_K=0),
                   fixed_axes=dict(clamp=[0,1,2]), fixed_K=dict(clamp=300), reference_K=300,
                   conductivity_W_mK=100, datum="clamp", observe=["port"],
                   windows=dict(left=dict(group="port", lower_m=[0,0,.003], upper_m=[.001,.004,.005],
                                          pressure_Pa=1e4, power_W=.25),
                                right=dict(group="port", lower_m=[.001,0,.003], upper_m=[.004,.004,.005],
                                           traction_Pa=[0,0,1e4], power_W=.75)))
        for size in (2., 1.):
            packet = cad_rebuild.review(self.old, self.path, dict(load=job), size_mm=size)
            left = packet["cases"]["load"]["windows"]["left"]
            np.testing.assert_allclose(left["force_N"], [0,0,-.04], atol=1e-12)
            np.testing.assert_allclose(left["moment_Nm"], [-8e-5,2e-5,0], atol=1e-12)
            result = cad_rebuild.batch(self.path, packet, approved_sha256=packet["sha256"])
            out = cad_rebuild.expand(result, "load")
            row = out["result"]
            self.assertAlmostEqual(max(row["temperature_K"]), 302.5)
            reactions = row["structure"]["reaction_N"]
            np.testing.assert_allclose(np.sum(reactions, axis=0), [0,0,-.08], atol=1e-10)
            nodes = out["case"]["structure"]["nodes_m"]
            np.testing.assert_allclose(np.cross(nodes, reactions).sum(axis=0),
                                       [-.00016,.00028,0], atol=1e-12)

    def test_sector(self):
        gmsh.initialize([],readConfigFiles=False,interruptible=False)
        try:
            gmsh.option.setNumber("General.Terminal",0)
            gmsh.model.occ.addCylinder(0,0,0,0,0,6,2,angle=1.5*np.pi)
            gmsh.model.occ.synchronize()
            gmsh.write(str(self.path))
        finally:
            gmsh.finalize()
        wall = [f for f in cad.prepare(self.path)["faces"].values() if f["type"]=="Cylinder"]
        old = cad.prepare(self.path, groups=dict(wall=wall), size_mm=1.5)
        sector = dict(axis_m=[[0,0,0],[0,0,.006]],radius_m=.002,side="outer",
                      start_radial=[1,0,0], span_rad=1.5*np.pi)
        def audit(**change):
            return cad_rebuild.rebind(old,self.path,cylinders=dict(wall=dict(sector,**change)),
                                      size_mm=.8)
        row = audit()
        self.assertTrue(row["within"],row)
        self.assertAlmostEqual(row["roles"]["wall"]["coverage"]["chart_m2"],18e-6*np.pi)
        self.assertFalse(audit(start_radial=[0,1,0])["within"])
        self.assertFalse(audit(span_rad=1.6*np.pi)["within"])

    def test_assembly_review(self):
        def instance(z, fixed):
            placement = dict(local_frame="cube", axes=np.eye(3).tolist(), origin_m=[0,0,z])
            return dict(step=self.path, reference=self.old, region="alloy", fixed_axes={fixed:[0,1,2]},
                        registration=dict(placement=placement, translation_m=dict.fromkeys(
                            ["clamp","port"], [0,0,z])))
        entries = dict(a=instance(0,"clamp"), b=instance(.004,"port"))
        job = dict(frame="part", instances=entries, materials=dict(alloy=dict(E_Pa=1e9,nu=0)),
                   pairs=[dict(a=["a","port"], b=["b","clamp"], kn_Pa_m=1e11,kt_Pa_m=1e10,
                               preload_Pa=1e4,mu=.3,slope_W_KN=.01,background_W_m2K=100)],
                   thermal=dict(conductivity_W_mK=dict(alloy=10), reference_K=300,
                                times_s=[0,.1,.2], initial_K=dict(a=300,b=300),
                                capacity_J_m3K=dict(alloy=2e6)),
                   stages=[dict(heaters=[dict(face=["b","port"],power_W=1)]),{}],
                   observations=dict(joint=dict(face=["b","clamp"], datum=["a","clamp"])))
        packet = cad_rebuild.review_assembly(**job)
        digest = packet["sha256"]
        self.assertTrue(digest)
        paths = dict.fromkeys(entries,self.path)
        def run():
            return cad_rebuild.run_assembly(paths,json.loads(json.dumps(packet)),approved_sha256=digest)
        output = run()
        self.assertAlmostEqual(output["observations"]["joint"]["centroid_m"][2],.004)
        fields = output["result"]
        self.assertAlmostEqual(np.dot(fields["capacity_J_K"],
                               np.subtract(fields["history"][-1]["temperature_K"],300)),.1)
        entries["b"]["registration"]["translation_m"]["port"] = [0,0,0]
        self.assertIsNone(cad_rebuild.review_assembly(**job)["sha256"])
        self.box(4,5)
        with self.assertRaisesRegex(ValueError,"STEP changed"):
            run()
        packet["inputs"]["pairs"][0]["mu"] = .4
        with self.assertRaisesRegex(ValueError,"approval"):
            run()

    def partition_job(self):
        gmsh.initialize([],readConfigFiles=False,interruptible=False)
        try:
            gmsh.option.setNumber("General.Terminal",0)
            occ = gmsh.model.occ
            box = occ.addBox(0,0,0,4,4,4)
            strip = occ.addRectangle(0,0,4,1,4)
            occ.fragment([(3,box)],[(2,strip)])
            occ.synchronize()
            gmsh.write(str(self.path))
        finally:
            gmsh.finalize()
        top = sorted([f for f in cad.prepare(self.path)["faces"].values()
                      if abs(f["center_mm"][2]-4)<1e-8],key=lambda f:f["area_mm2"])
        self.assertEqual(len(top),2)
        split = cad.prepare(self.path,size_mm=2,groups=dict(
            clamp=self.groups()["clamp"],left=[top[0]],right=[top[1]]))
        self.box(4,4)
        base = dict(step=self.path,reference=self.old,region="alloy",fixed_axes={"clamp":[0,1,2]})
        cap = dict(step=self.path,reference=split,region="alloy",fixed_axes={"port":[0,1,2]},
                   registration=dict(size_mm=1.5,partitions=dict(port=["left","right"]),
                        placement=dict(local_frame="local",axes=np.eye(3).tolist(),origin_m=[0,0,.004]),
                        translation_m=dict.fromkeys(["clamp","port"],[0,0,.004])))
        stage = dict(loads=[dict(face=["b","left"],force_N=[0,0,-1])],
                     heaters=[dict(face=["b","right"],power_W=2)])
        return dict(frame="part",instances=dict(a=base,b=cap),
            materials=dict(alloy=dict(E_Pa=1e9,nu=0)),
            pairs=[dict(a=["a","port"],b=["b","clamp"],kn_Pa_m=1e11,kt_Pa_m=1e10,
                        preload_Pa=1e4,mu=.3,slope_W_KN=.01,background_W_m2K=100)],
            thermal=dict(conductivity_W_mK=dict(alloy=10),reference_K=300,
                         times_s=[0,.1],initial_K=dict(a=300,b=300),capacity_J_m3K=dict(alloy=2e6)),
            stages=[stage])

    def test_restore_partition(self):
        job = self.partition_job()
        stage = job["stages"][0]
        packet = cad_rebuild.review_assembly(**job)
        self.assertEqual(stage["loads"][0]["face"],["b","left"])
        out = cad_rebuild.run_assembly(dict.fromkeys("ab",self.path),packet,approved_sha256=packet["sha256"])
        nodes = np.asarray(out["case"]["structure"]["nodes_m"])
        row = out["case"]["steps"][0]
        np.testing.assert_allclose(np.cross(nodes,row["loads_N"]).sum(axis=0),[-.002,.0005,0],atol=1e-13)
        np.testing.assert_allclose(np.asarray(row["extra_power_W"]) @ nodes,[.005,.004,.016])
        fields = out["result"]
        self.assertAlmostEqual(np.dot(fields["capacity_J_K"],
                               np.subtract(fields["history"][-1]["temperature_K"],300)),.2)

    def test_conformal(self):
        job = self.partition_job()
        cap = job["instances"]["b"]
        cap["registration"]["conformal"] = True
        cap.update(fixed_axes={"left":[0,1,2]},fixed_K={"left":300})
        packet = cad_rebuild.review_assembly(**job)
        marks = packet["placed"]["b"]["imprint"]
        self.assertAlmostEqual(marks["left"]["common_m2"]*1e6,4)
        self.assertAlmostEqual(marks["right"]["common_m2"]*1e6,12)
        out = cad_rebuild.run_assembly(dict.fromkeys("ab",self.path),packet,approved_sha256=packet["sha256"])
        case = out["case"]
        xyz = np.asarray(case["structure"]["nodes_m"])
        top = np.isclose(xyz[:,2],.008)
        left = top & (xyz[:,0] <= .0010000001)
        right = top & ~left
        self.assertEqual(set(map(int,case["thermal"]["fixed_K"])),set(np.flatnonzero(left)))
        fields = out["result"]["history"][0]
        disp = np.asarray(fields["structure"]["displacement_m"])
        temp = np.asarray(fields["temperature_K"])
        np.testing.assert_allclose(disp[left],0,atol=1e-14)
        np.testing.assert_allclose(temp[left],300)
        self.assertGreater(temp[right].max(),300)
        self.assertGreater(np.linalg.norm(disp[right]),0)
        packet["inputs"]["bodies"]["b"]["fixed_axes"] = {"port":[0,1,2]}
        with self.assertRaisesRegex(ValueError,"approval"):
            cad_rebuild.run_assembly(dict.fromkeys("ab",self.path),packet,approved_sha256=packet["sha256"])

    def test_conformal_contact(self):
        job = self.partition_job()
        cap,base = job["instances"]["b"],job["instances"]["a"]
        base.update(reference=cap["reference"],registration=dict(conformal=True,
                     partitions={"port":["left","right"]}))
        axes = np.diag([1,-1,-1]).tolist()
        offset = [0,.004,.008]
        cap.update(fixed_axes={"clamp":[0,1,2]})
        cap["registration"].update(conformal=True,rotation_axes=dict.fromkeys(["port","clamp"],axes),
                translation_m=dict.fromkeys(["port","clamp"],offset),
                placement=dict(local_frame="cap",axes=axes,origin_m=offset))
        job["stages"] = [{}]
        job["pairs"] = [dict(job["pairs"][0],a=["a",name],b=["b",name],overlap_m2=area,preload_Pa=p)
                        for name,area,p in [("left",4e-6,1e4),("right",12e-6,2e4)]]
        packet = cad_rebuild.review_assembly(**job)
        out = cad_rebuild.run_assembly(dict.fromkeys("ab",self.path),packet,approved_sha256=packet["sha256"])
        for i in range(2):
            self.assertAlmostEqual(out["result"]["overlap"][str(i)]["uncovered_b_m2"]*1e6,0)

    def test_conformal_single(self):
        cap = self.partition_job()["instances"]["b"]
        job = dict(source="synthetic",material=dict(E_Pa=1e9,nu=0),fixed_axes={"left":[0,1,2]},
                   fixed_K={"left":300},reference_K=300,conductivity_W_mK=10,
                   datum="left",observe=["right"],pressure_Pa={"right":1e4},power_W={"right":2})
        packet = cad_rebuild.review(cap["reference"],self.path,{"load":job},conformal=True,
                                    **cap["registration"])
        output = cad_rebuild.batch(self.path,packet,approved_sha256=packet["sha256"])["cases"]["load"]["output"]
        xyz = np.asarray(output["case"]["structure"]["nodes_m"])
        force = output["result"]["structure"]["reaction_N"]
        np.testing.assert_allclose(np.sum(force,axis=0),[0,0,.12],atol=1e-10)
        np.testing.assert_allclose(np.cross(xyz,force).sum(axis=0),[.00024,-.0003,0],atol=1e-11)

    def test_persistent_roles(self):
        identity = dict(step_sha256=self.old["audit"]["step_sha256"],instance_id="mount-7",
                        role_ids={"clamp":"F1","port":"F2"})
        old = cad.prepare(self.path, groups=self.groups(), size_mm=3, identity=identity)
        self.box(4,6)
        groups = self.groups()
        new = dict(identity,step_sha256=cad.prepare(self.path)["step_sha256"],
                   role_ids={"fixed":"F1","hot":"F2"})
        opts = dict(translation_m={"port":[0,0,.002]},
                    proposed_groups={"fixed":groups["clamp"],"hot":groups["port"]})
        job = dict(source="synthetic",material=dict(E_Pa=1e9,nu=0),fixed_axes={"clamp":[0,1,2]},
                   fixed_K={"clamp":300},reference_K=300,conductivity_W_mK=100,
                   datum="clamp",observe=["port"],pressure_Pa={"port":1e4},power_W={"port":1})
        packet = cad_rebuild.review(old,self.path,{"load":job},identity=new,**opts)
        self.assertEqual(packet["audit"]["identity"]["external_names"]["port"],"hot")
        result = cad_rebuild.batch(self.path,packet,approved_sha256=packet["sha256"])
        output = result["cases"]["load"]["output"]
        self.assertEqual(output["case"]["metadata"]["cad"]["identity"]["role_ids"],identity["role_ids"])
        self.assertAlmostEqual(max(output["result"]["temperature_K"]),303.75)
        self.assertAlmostEqual(np.sum(output["result"]["structure"]["reaction_N"],axis=0)[2],.16)
        for bad in (None, dict(new,instance_id="mount-8"),
                    dict(new,step_sha256=identity["step_sha256"]),
                    dict(new,role_ids={"fixed":"F1","hot":"F1"}),
                    dict(new,role_ids={"fixed":"F1","hot":"F3"})):
            rejected = cad_rebuild.review(old,self.path,{"load":job},identity=bad,**opts)
            self.assertIsNone(rejected["sha256"])
            self.assertIn("identity_error",rejected["audit"])
        # Same visible names and geometry, but the IDs have traded places.
        swapped = dict(new,role_ids={"port":"F1","clamp":"F2"})
        rejected = cad_rebuild.review(old,self.path,{"load":job},identity=swapped,
            proposed_groups=groups,translation_m=opts["translation_m"])
        self.assertFalse(rejected["audit"]["roles"]["port"]["agrees"])
        self.assertIsNone(rejected["sha256"])

    def test_duplicate_instances(self):
        groups = self.groups()
        identity = dict(step_sha256=self.old["audit"]["step_sha256"],instance_id="fixture-1",
                        role_ids={"clamp":"F1","port":"F2"})
        old = cad.prepare(self.path, groups=groups, size_mm=3, identity=identity)
        entry = dict(step=self.path,reference=old,region="alloy",fixed_axes={"clamp":[0,1,2]},
                     registration=dict(identity=identity,proposed_groups=groups))
        with self.assertRaisesRegex(ValueError,"distinct persistent instance IDs"):
            cad_rebuild.review_assembly(frame="part", instances=dict(a=entry,b=entry),
                                        materials=dict(alloy=dict(E_Pa=1e9,nu=0)))
