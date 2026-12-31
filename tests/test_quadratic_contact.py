import unittest

import numpy as np

from os_physics import examples, quadratic_heat, solid, solve


class QuadraticContact(unittest.TestCase):
    def setUp(self):
        # Mirrored tetrahedra sharing a geometric but not topological face.
        x = [[0,0,0], [1,0,0], [0,1,0]]
        self.solid = dict(nodes_m=x+[[0,0,1]]+x+[[0,0,-1]],
                          tetrahedra=[[0,1,2,3],[4,6,5,7]], frame="bench",
                          material_ids=[0,0], order=2, fixed=list(range(24)),
                          materials=[dict(E_Pa=1e6,nu=.25,alpha_per_K=1e-5)])
        self.patch = dict(faces=[[0,1,2]], other=[[4,5,6]], kn_Pa_m=1e5,
                          kt_Pa_m=1e4, mu=.2, slope_W_KN=.5, preload_Pa=4.)
        self.thermal = dict(times_s=[0.,1.], conductivity_W_mK=[1.], capacity_J_m3K=[10.],
                            generation_W_m3=[10.,0.], reference_K=300., initial_K=300.)
        self.job = dict(kind="surface_contact", structure=self.solid, patches=[self.patch],
                        thermal=self.thermal, relaxation=1., steps=[{}])

    def test_pressure_operator(self):
        row = solve(self.job)["history"][0]
        # p=4 Pa, h=2 W/(m² K). Compare to exact integration of constant h.
        expected = quadratic_heat.solve(self.solid["nodes_m"],self.solid["tetrahedra"],[0,0],
            contacts=[dict(faces=[[0,1,2]], other=[[4,5,6]], h_W_m2K=2.)], **self.thermal)
        self.assertAlmostEqual(sum(row["heat_out_W"]),expected["history"][0]["contact_W"][0])
        for key in ("temperature_K","mid_temperature_K"):
            np.testing.assert_allclose(row[key],expected[key],atol=1e-12,rtol=0)
        r = solid.solve(**self.solid,**expected["moments"])
        # Uniform tractions have zero P2 vertex loads.
        np.testing.assert_allclose(r["reaction_N"],row["structure"]["reaction_N"],atol=1e-11)
        self.assertAlmostEqual(row["resultants"][0]["force_N"][2],2.)
        self.assertAlmostEqual(row["imbalance_J"],0.)

    def test_sliding_partner(self):
        self.job["steps"] = [dict(prescribed_m=[[3*i,1e-3] for i in range(4,8)])]
        out = solve(dict(self.job,friction_heat_to_faces=[.3]))
        row = out["history"][0]
        work = .5*.8*(1e-3-.8/1e4)
        self.assertAlmostEqual(sum(row["slip_work_J"]),work)
        first = [i<4 for i in range(8)] + [a<4 for a,b in out["mid_edges"]]
        watts = np.array(row["friction_nodal_W"])
        self.assertAlmostEqual(watts[first].sum(),.3*work)
        self.assertAlmostEqual(watts[~np.array(first)].sum(),.7*work)
        self.assertAlmostEqual(row["imbalance_J"],0.)

    def test_moving_lens(self):
        job = examples.load("lens_seat")
        job["shape"] = [2,6,1]
        job["order"] = job["thermal"]["order"] = 2
        job["refraction"]["quadratic"] = True
        job["seat"]["moves_m"][-1][0] = 5e-6
        result = solve(job)
        self.assertEqual(solve(result["case"]),result["contact"])
        first, opened, last = result["contact"]["history"]
        self.assertEqual(set(opened["state"]), {"open"})
        self.assertGreater(sum(first["conductance_W_K"]),sum(opened["conductance_W_K"]))
        self.assertGreater(sum(last["slip_work_J"]),0.)
        self.assertAlmostEqual(last["input_W"],.23+.6*sum(last["slip_work_J"]))
        for row,trace in zip(result["contact"]["history"], result["optical_history"]):
            self.assertAlmostEqual(row["imbalance_J"],0.)
            path = trace["refraction"]["displaced"][0]["path"]
            self.assertEqual(path["temperature"],"quadratic_heat")

    def test_barrel_edges_and_hot_bath(self):
        job = examples.load("lens_seat")
        job["shape"] = [2,6,1]
        job["order"] = job["thermal"]["order"] = 2
        job["thermal"]["times_s"] = [0,1]
        job["seat"]["moves_m"] = [[0,0,1e-6]]
        job["refraction"]["quadratic"] = True
        job["seat"]["contact"].pop("interior_level")
        job["seat"]["contact"]["bath_K"] = 302.
        job["seat"]["barrel"] = dict(height_m=.006, layers=1, conductivity_W_mK=15.,
            capacity_J_m3K=2e6, initial_K=300., conductance_W_m2K=500.,
            material=dict(E_Pa=2e9,nu=.3,rho_kg_m3=2000.,alpha_per_K=1e-5))
        result = solve(job)
        row = result["contact"]["history"][0]
        self.assertLess(row["bath_out_W"][0],0.)
        self.assertAlmostEqual(row["input_W"],.23+sum(row["slip_work_J"]))
        self.assertAlmostEqual(row["imbalance_J"],0.)
        self.assertLess(len(result["thermal"]["mid_edges"]), len(result["contact"]["mid_edges"]))
        self.assertEqual(result["refraction"]["displaced"][0]["status"],"transmitted")

    def test_stream_lens(self):
        from tempfile import TemporaryDirectory
        from os_physics import field_store
        job = examples.load("lens_seat")
        job["shape"] = [2,6,1]
        job["order"] = job["thermal"]["order"] = 2
        job["refraction"]["quadratic"] = True
        job["seat"]["moves_m"][-1][0] = 5e-6
        result = solve(job)
        case = result["case"]
        with TemporaryDirectory() as root:
            path = root+"/run"
            kw = dict(source="lens", revision="test")
            field_store.stream(path, case, stop=1, **kw)
            field_store.stream(path, case, resume=True, **kw)
            field_store.stream(path, case, replay_from=0, **kw)
            last = result["contact"]["history"][-1]
            np.testing.assert_array_equal(field_store.array(path+"/step-000000002", "mid_temperature"),
                                          last["mid_temperature_K"])
            for i in (0,1):
                audit = field_store.audit(path, start=i)
                self.assertAlmostEqual(audit["imbalance_J"], 0.)
                self.assertAlmostEqual(audit["enthalpy_change_J"], audit["summed_storage_J"])
                self.assertAlmostEqual(audit["slip_work_J"], sum(
                    sum(r["slip_work_J"]) for r in result["contact"]["history"][i:]))

    def test_split_partner(self):
        self.solid["nodes_m"].append([.5,0,0])
        self.solid.update(tetrahedra=[[0,1,2,3],[4,6,8,7],[8,6,5,7]],
                          material_ids=[0]*3, fixed=list(range(27)))
        self.thermal.update(generation_W_m3=[10,0,0])
        self.patch.update(nonmatching=True, faces=[[0,2,1]], other=[[4,8,6],[8,5,6]], interior_level=1)
        out = solve(self.job)
        row = out["history"][0]
        self.assertAlmostEqual(row["imbalance_J"], 0.)
        self.assertAlmostEqual(out["overlap"]["0"]["area_m2"], .5)
        report = row["resultants"][0]["transfer"]
        np.testing.assert_allclose(report["a"]["force_N"], [0,0,2])
        np.testing.assert_allclose(report["a"]["moment_Nm"], [2/3,-2/3,0], atol=1e-12)
        for key in ("balance_N", "balance_Nm"):
            np.testing.assert_allclose(report[key], 0, atol=1e-12)
        # The quadratic trace must reproduce the same polynomial on either side.
        from os_physics._quadratic_contact import interfaces
        edges = [tuple(e) for e in out["mid_edges"]]
        x = np.array(self.solid["nodes_m"], float)
        *_, pos, _, a, b = interfaces(x, self.solid["tetrahedra"], edges, [self.patch], "bench")
        coords = np.vstack((x, x[np.asarray(edges)].mean(axis=1)))
        for side in (a,b):
            np.testing.assert_allclose(side @ coords**2, pos**2, atol=1e-14)

    def test_independent_barrel(self):
        job = examples.load("lens_seat")
        job["shape"] = [2,6,1]
        job["order"] = job["thermal"]["order"] = 2
        job["refraction"]["quadratic"] = True
        job["seat"]["barrel"] = dict(height_m=.006, layers=1, conductivity_W_mK=15.,
            radial_bands=2, capacity_J_m3K=2e6, initial_K=300., conductance_W_m2K=500.,
            material=dict(E_Pa=2e9,nu=.3,rho_kg_m3=2000.,alpha_per_K=1e-5))
        with self.assertRaisesRegex(ValueError, "flat"):
            solve(job)
        job["curvature_per_m"][0] = 0.
        result = solve(job)
        patch = result["case"]["patches"][0]
        self.assertEqual((len(patch["faces"]),len(patch["other"])),(12,24))
        area = 3*np.sin(np.pi/3)*(job["radius_m"]**2-job["clear_radius_m"]**2)
        self.assertAlmostEqual(result["contact"]["overlap"]["0"]["area_m2"],area,14)
        for row in result["contact"]["history"]:
            self.assertAlmostEqual(row["imbalance_J"],0.)
        self.assertEqual(result["refraction"]["displaced"][0]["status"],"transmitted")

    def test_curved_heater(self):
        job = examples.load("lens_seat")
        job["shape"] = [2,6,1]
        job["order"] = job["thermal"]["order"] = 2
        job["refraction"]["quadratic"] = True
        job["thermal"]["times_s"] = [0,1]
        job["seat"]["moves_m"] = [[5e-6,0,1e-6]]
        barrel = job["seat"]["barrel"] = dict(height_m=.006, layers=1, conductivity_W_mK=15.,
            radial_bands=1, capacity_J_m3K=2e6, initial_K=300., conductance_W_m2K=500.,
            material=dict(E_Pa=2e9,nu=.3,rho_kg_m3=2000.,alpha_per_K=1e-5))
        barrel["sector_splits"] = [3,1,1,1,1,2]
        job["thermal"]["sources"]["foil"] = dict(patch="barrel_base", power_W=.1, source="synthetic")
        result = solve(job)
        case = result["case"]
        self.assertEqual(len(case["patches"]), 6)
        xyz = np.array(case["structure"]["nodes_m"])
        for i, patch in enumerate(case["patches"]):
            a,b,c = xyz[patch["faces"]].transpose(1,0,2)
            area = np.linalg.norm(np.cross(b-a,c-a),axis=1).sum()/2
            self.assertAlmostEqual(result["contact"]["overlap"][str(i)]["area_m2"],area,14)
        row = result["contact"]["history"][0]
        self.assertAlmostEqual(row["input_W"], .33+sum(row["slip_work_J"]), places=12)
        self.assertAlmostEqual(row["imbalance_J"], 0.)
        self.assertEqual(result["refraction"]["displaced"][1]["status"], "blocked_barrel")

    def test_remesh_curved_bands(self):
        job = examples.load("lens_seat")
        job.update(shape=[3,6,1], seat_bands=2, order=2)
        job["thermal"].update(order=2, times_s=[0,1])
        job["refraction"]["quadratic"] = True
        job["seat"]["moves_m"] = [[5e-6,0,1e-6]]
        barrel = job["seat"]["barrel"] = dict(height_m=.006, layers=1, conductivity_W_mK=15.,
            radial_bands=1, sector_splits=1, capacity_J_m3K=2e6, initial_K=300.,
            conductance_W_m2K=500., material=dict(E_Pa=2e9,nu=.3,rho_kg_m3=2000.,alpha_per_K=1e-5))
        old = solve(job)
        barrel.update(radial_bands=2, sector_splits=[2,1,1,1,1,1])
        new = solve(dict(job, remesh_from=old))
        patches = new["case"]["patches"]
        self.assertEqual(len(patches), 12)
        self.assertEqual(sum(len(p["other"]) for p in patches), 56)
        self.assertEqual(new["optical_history"][0]["elapsed_s"], 2.)
        for body in new["remesh"]["materials"]:
            self.assertAlmostEqual(body["before_J"], body["after_J"], 12)
        row = new["contact"]["history"][0]
        self.assertAlmostEqual(row["imbalance_J"], 0., 12)
        # Each facet is a trapezoid with chord lengths r and R at 60 degrees.
        radii = np.linspace(job["clear_radius_m"], job["radius_m"], 3)
        c = job["curvature_per_m"][0]
        sag = (1-np.sqrt(1-(c*radii)**2))/c
        for i in range(12):
            band = i//6
            a,b = radii[band:band+2]
            area = (a+b)/2*np.hypot((b-a)*np.cos(np.pi/6), np.diff(sag)[band])
            self.assertAlmostEqual(new["contact"]["overlap"][str(i)]["area_m2"], area, 14)
            prior = old["contact"]["history"][0]["resultants"][i]["cumulative_slip_work_J"]
            self.assertAlmostEqual(row["resultants"][i]["cumulative_slip_work_J"],
                                   prior + row["resultants"][i]["slip_work_J"], 14)

    def test_barrel_interception(self):
        job = examples.load("lens_seat")
        job.update(shape=[3,6,1], seat_bands=2, order=2)
        job["thermal"].update(order=2, times_s=[0,1], sources={})
        job["refraction"]["quadratic"] = True
        job["seat"]["moves_m"] = [[5e-6,0,1e-6]]
        job["seat"]["barrel"] = dict(height_m=.006, layers=1, conductivity_W_mK=15.,
            radial_bands=1, sector_splits=1, capacity_J_m3K=2e6, initial_K=300.,
            conductance_W_m2K=500., material=dict(E_Pa=2e9,nu=.3,rho_kg_m3=2000.,alpha_per_K=1e-5))
        dark = solve(job)
        stage = dict(source="synthetic", pitch_m=[.005,.0002], pixel_W=[[[.4,.2]]])
        spec = dict(stage=stage, port=0, frame="cell", origin_m=[.0105,.0009,-.01],
                    targets=dict(barrel_base=.75), max_hits=2)
        job["thermal"]["sources"]["beam"] = dict(solid_stop=spec)
        first = solve(job)
        self.assertNotEqual(first["surfaces"]["front"]["sag_rms_m"],
                            dark["surfaces"]["front"]["sag_rms_m"])
        self.assertNotEqual(first["refraction"]["displaced"][0]["path"]["optical_path_m"],
                            dark["refraction"]["displaced"][0]["path"]["optical_path_m"])
        spec["geometry"] = "previous"
        with self.assertRaisesRegex(ValueError, "same mesh"):
            solve(job)
        second = solve(dict(job, remesh_from=first))
        z = []
        for result in (first, second):
            report = result["case"]["metadata"]["solid_stops"]["beam"]
            self.assertAlmostEqual(report["escaped_W"], .3)
            self.assertAlmostEqual(sum(report["absorbed_W"]), .3)
            self.assertEqual(report["unresolved_W"], 0.)
            row = result["contact"]["history"][0]
            self.assertAlmostEqual(row["input_W"]-sum(row["slip_work_J"]), .3, 12)
            self.assertAlmostEqual(row["imbalance_J"], 0., 12)
            z.append(report["paths"][0]["hits"][0]["point_m"][2])
        # A fixed vertical ray intersects a translated plane at a new height.
        normal = first["case"]["metadata"]["solid_stops"]["beam"]["paths"][0]["hits"][0]["direction"]
        n = np.array(normal)-[0,0,1]
        self.assertAlmostEqual(z[1]-z[0], n @ job["seat"]["moves_m"][0]/n[2], 12)

    def test_barrel_sectors(self):
        job = examples.load("lens_seat")
        job["shape"] = [2,6,1]
        job["curvature_per_m"][0] = 0.
        job["order"] = job["thermal"]["order"] = 2
        job["refraction"]["quadratic"] = True
        job["thermal"]["times_s"] = [0,1]
        job["seat"]["moves_m"] = [[5e-6,0,1e-6]]
        barrel = job["seat"]["barrel"] = dict(height_m=.006, layers=1, conductivity_W_mK=15.,
            radial_bands=1, capacity_J_m3K=2e6, initial_K=300., conductance_W_m2K=500.,
            material=dict(E_Pa=2e9,nu=.3,rho_kg_m3=2000.,alpha_per_K=1e-5))
        old = solve(job)
        barrel["sector_splits"] = [3,1,1,1,1,2]
        result = solve(dict(job, remesh_from=old))
        patch = result["case"]["patches"][0]
        self.assertEqual((len(patch["faces"]),len(patch["other"])), (12,18))
        ring = np.array(result["case"]["structure"]["nodes_m"])[np.unique(patch["other"])][:9]
        np.testing.assert_allclose(ring[[1,-1],:2]/job["clear_radius_m"],
                                   [[5/6,np.sqrt(3)/6],[.75,-np.sqrt(3)/4]])
        area = 3*np.sin(np.pi/3)*(job["radius_m"]**2-job["clear_radius_m"]**2)
        self.assertAlmostEqual(result["contact"]["overlap"]["0"]["area_m2"],area,14)
        for body in result["remesh"]["materials"]:
            self.assertAlmostEqual(body["before_J"],body["after_J"],12)
        self.assertAlmostEqual(result["contact"]["history"][0]["imbalance_J"],0.)
        self.assertEqual(result["refraction"]["displaced"][0]["status"],"transmitted")
        for bad in (True, 0, [2]*5, [1]*5+[0]):
            barrel["sector_splits"] = bad
            with self.assertRaisesRegex(ValueError,"sector_splits"):
                solve(job)

    def test_remesh_barrel(self):
        from tempfile import TemporaryDirectory
        from os_physics import quadratic_remesh, field_store
        job = examples.load("lens_seat")
        job["refraction"]["quadratic"] = True
        job["shape"] = [2,6,1]
        job["curvature_per_m"][0] = 0.
        job["order"] = job["thermal"]["order"] = 2
        job["thermal"]["times_s"] = [0,1]
        job["seat"]["moves_m"] = [[5e-6,0,1e-6]]
        job["seat"]["barrel"] = dict(height_m=.006, layers=1, conductivity_W_mK=15.,
            radial_bands=1, capacity_J_m3K=2e6, initial_K=300., conductance_W_m2K=500.,
            material=dict(E_Pa=2e9,nu=.3,rho_kg_m3=2000.,alpha_per_K=1e-5))
        old = solve(job)
        job["seat"]["barrel"]["radial_bands"] = 2
        job["seat"]["moves_m"][0][0] = 8e-6
        new = solve(job)
        r = quadratic_remesh.transfer(old["case"],old["contact"],new["case"])
        for body in r["materials"]:
            self.assertAlmostEqual(body["before_J"],body["after_J"],12)
        after = solve(r["case"])
        self.assertIn("pairs",after["contact_transfer"])
        continued = solve(dict(job, remesh_from=old))
        self.assertEqual(continued["contact"], after)
        self.assertEqual(continued["remesh"]["materials"], r["materials"])
        self.assertEqual(continued["optical_history"][0]["elapsed_s"], 2.)
        trace = continued["refraction"]["displaced"][0]["path"]
        self.assertEqual(trace["temperature"], "quadratic_heat")
        self.assertNotEqual(trace["optical_path_m"],
                            new["refraction"]["displaced"][0]["path"]["optical_path_m"])
        job["thermal"]["times_s"] = [0,.25,1.]
        job["seat"]["moves_m"] *= 2
        final = solve(dict(job, remesh_from=continued))
        self.assertEqual([row["elapsed_s"] for row in final["optical_history"]], [2.25, 3.])
        self.assertEqual(final["optical_history"][-1]["stress_optic"], final["stress_optic"])
        prior = sum(old["contact"]["history"][0]["slip_work_J"])
        self.assertGreater(prior,0)
        row = after["history"][0]
        self.assertAlmostEqual(row["resultants"][0]["cumulative_slip_work_J"],
                               prior+sum(row["slip_work_J"]),14)
        with TemporaryDirectory() as root:
            field_store.stream(root+"/run",r["case"],source="lens",revision="trial")
            audit = field_store.audit(root+"/run")
            self.assertAlmostEqual(audit["enthalpy_change_J"],row["stored_J"],10)
