import unittest
import numpy as np
from os_physics import examples, solve
from os_physics.lens_clamp import figure


class Lens(unittest.TestCase):
    def test_weight_and_preload(self):
        case = examples.load("lens_clamp")
        r = solve(case)
        np.testing.assert_allclose(r["fields"]["foundation_force_N"],
            [0,0,3+9.81*2200*r["volume_m3"]], atol=1e-9)
        front = r["surfaces"]["front"]
        self.assertGreater(front["sag_rms_m"], 0.)
        self.assertAlmostEqual(sum(front["weights"]), 1.)
        points = np.asarray(front["samples_m"])
        posed = (points+front["residual_m"]) @ np.array(front["pose"]["rotation"]).T
        posed += front["pose"]["translation_m"]
        self.assertGreater(np.linalg.norm(posed-points), 0.)

    def test_polygon_volume_and_coverage(self):
        case = examples.load("lens_clamp")
        case.update(order=1, curvature_per_m=[0.,0.], pad_forces_N=.25)
        for nr, bands in [(4,1),(8,2)]:
            r = solve(dict(case, shape=[nr,12,2], seat_bands=bands))
            self.assertAlmostEqual(r["volume_m3"], 3*.015**2*.005, places=15)
            self.assertAlmostEqual(r["surfaces"]["back"]["area_m2"], 3*.01125**2)
            self.assertAlmostEqual(r["fields"]["foundation_resultants"][0]["area_m2"],
                                   3*(.015**2-.01125**2))
            self.assertEqual(len(r["case"]["tetrahedra"]), (6*nr-3)*12*2)

    def test_pose_removed_once(self):
        points = np.array([[0.,0.,0.],[.01,0.,0.],[.01,.01,.001],[0.,.01,0.]])
        rot = np.array([[0.,1.,0.],[-1.,0.,0.],[0.,0.,1.]])
        u = points @ rot.T + [.003,.002,.001]-points
        f = figure(points,np.array([[0,1,2],[0,2,3]]),dict(displacement_m=u))
        np.testing.assert_allclose(f["pose"]["rotation"],rot,atol=1e-14)
        self.assertLess(f["sag_rms_m"],1e-16)

    def test_invalid_edges(self):
        case = examples.load("lens_clamp")
        for invalid in (dict(pad_forces_N=[1]), dict(curvature_per_m=[50,-50]),
                        dict(clear_radius_m=.02), dict(seat_bands=4)):
            with self.assertRaises(ValueError):
                solve(dict(case, **invalid))

    def test_known_shear_along_ray(self):
        from os_physics._lens_optic import evaluate
        for order in (1,2):
            case = examples.load("lens_clamp")
            spec = case.pop("stress_optic")
            case.update(order=order, curvature_per_m=[0,0])
            result = solve(case)
            motion = result["fields"]
            x = np.asarray(result["case"]["nodes_m"])
            def shear(points):
                u = np.zeros_like(points)
                u[:,0] = points[:,1]*1e-4
                return u.tolist()
            motion["displacement_m"] = shear(x)
            if order == 2:
                motion["mid_displacement_m"] = shear(x[motion["mid_edges"]].mean(axis=1))
            p = evaluate(result["case"],motion,result["surfaces"],**spec)["probes"][0]
            phase = np.pi*3.5e-12*72e9/1.17*1e-4*.005/5.32e-7
            self.assertAlmostEqual(p["crossed_fraction"],np.sin(phase)**2,places=13)
            self.assertAlmostEqual(sum(s["length_m"] for s in p["segments"]),.005)
            j = np.array(p["real"])+1j*np.array(p["imag"])
            np.testing.assert_allclose(j.conj().T @ j,np.eye(2),atol=1e-13)

    def test_probe_limits(self):
        case = examples.load("lens_clamp")
        case["order"] = 1
        for change, reason in [(dict(xy_m=[[.014,.001]]),"outside"),
                               (dict(xy_m=[[0.,0.]]),"ambiguous"),
                               (dict(max_difference_Pa=1e-3),"exceeds")]:
            with self.assertRaisesRegex(ValueError,reason):
                solve(dict(case,stress_optic=dict(case["stress_optic"],**change)))

    def test_plate_through_heat(self):
        case = examples.load("lens_heat")
        case.pop("stress_optic")
        case.update(order=1, pad_stops=[], curvature_per_m=[0,0])
        thermal = case["thermal"]
        thermal["sources"] = dict(light=dict(patch="front",power_W=.23,source="test"))
        thermal["baths"] = dict(back=dict(bath_K=300,h_W_m2K=500))
        result = solve(case)
        z = np.asarray(result["case"]["nodes_m"])[:,2]
        expected = .23/(3*.015**2)*(1/500+z/1.4)
        np.testing.assert_allclose(result["case"]["delta_K"],expected,atol=1e-10)
        with self.assertRaisesRegex(ValueError,"derives"):
            solve(dict(case, delta_K=0.))

    def test_hot_retainer(self):
        r = solve(examples.load("lens_heat"))
        self.assertAlmostEqual(r["thermal"]["thermal_baths"][0]["heat_W"],.23)
        fields = r["fields"]
        first, second = fields["stop_resultants"]
        self.assertLess(first["normal_force_N"],0.)
        self.assertEqual(second["normal_force_N"],0.)
        self.assertAlmostEqual(fields["foundation_force_N"][2]+first["normal_force_N"],
                               9.81*2200*r["volume_m3"])
        self.assertGreater(r["stress_optic"]["probes"][0]["crossed_fraction"],0.)

    def test_transient_lens(self):
        case = examples.load("lens_heat")
        case.pop("stress_optic")
        case.update(order=1, pad_stops=[])
        case["thermal"].update(times_s=[0,1,3],initial_K=300,capacity_J_m3K=[1.6e6])
        case["thermal"]["sources"]["heater"]["power_scale"] = [1,0]
        result = solve(case)
        rows = result["thermal"]["intervals"]
        self.assertAlmostEqual(sum(r["input_J"] for r in rows),.63)
        self.assertAlmostEqual(sum(r["stored_J"]+r["sink_J"] for r in rows),.63)

    def test_oblique_plate(self):
        case = examples.load("lens_clamp")
        case.pop("stress_optic")
        spec = dict(source="test plate", index=1.5,
                    origins_m=[[.002,.001,-.001],[.009,.001,-.001]],
                    directions=[[.75,0,1]]*2)
        for order in (1,2):
            case.update(order=order, curvature_per_m=[0.,0.], refraction=spec,
                        pad_forces_N=0, gravity_m_s2=[0.,0.,0.])
            trace = solve(case)["refraction"]
            for state in ("reference","displaced"):
                passed, blocked = trace[state]
                self.assertEqual(passed["status"], "transmitted")
                self.assertEqual(blocked["status"], "blocked_front")
                self.assertAlmostEqual(passed["internal_path_m"], .005/np.sqrt(1-.4**2))
                self.assertAlmostEqual(passed["hits"][0]["direction"][0], .4)
                np.testing.assert_allclose(passed["hits"][1]["direction"], [.6,0,.8],atol=1e-13)

    def test_curved_coverage(self):
        case = examples.load("lens_heat")
        case.update(order=1)
        spec = case["refraction"]
        spec["origins_m"].append([0,0,-.01])
        spec["directions"].append([0,0,1])
        trace = solve(case)["refraction"]
        for state in ("reference","displaced"):
            rows = trace[state]
            self.assertEqual([r["status"] for r in rows[:3]],["transmitted","blocked_back","miss"])
            self.assertLess(rows[0]["hits"][1]["direction"][0],0)
        self.assertEqual(trace["reference"][3]["status"],"edge_back")
        self.assertNotEqual(trace["reference"][0]["internal_path_m"],
                            trace["displaced"][0]["internal_path_m"])

    def test_oblique_fresnel_and_uniform_retarder(self):
        from os_physics._lens_trace import evaluate
        job = examples.load("lens_path")
        job.pop("thermal")
        job.pop("stress_optic")
        job.update(curvature_per_m=[0,0], pad_stops=[], gravity_m_s2=[0,0,0])
        spec = job.pop("refraction")
        spec.update(origins_m=[[.002,.001,-.001]], directions=[[.75,0,1]])
        result = solve(job)
        case, motion = result["case"], result["fields"]
        case["delta_K"] = [10.]*len(case["nodes_m"])
        motion["stress_Pa"] = [[0,1e6,0,0,0,0]]*len(case["tetrahedra"])
        data = evaluate(case, motion, result["surfaces"], **spec)["displaced"][0]
        trans = data["transmission"]
        matrix = np.array(trans["real"])+1j*np.array(trans["imag"])
        cosine = np.sqrt(1-.4**2)
        length = .005/cosine
        self.assertAlmostEqual(data["path"]["optical_path_m"], length*1.5001)
        rs = (.8-1.5*cosine)/(.8+1.5*cosine)
        rp = (1.2-cosine)/(1.2+cosine)
        phase = np.pi*length*3.5e-6/532e-9
        s, p = np.array([0,1,0]), np.array([.8,0,-.6])
        np.testing.assert_allclose(matrix @ s, (1-rs**2)*np.exp(1j*phase)*s, atol=1e-12)
        np.testing.assert_allclose(matrix @ p, (1-rp**2)*np.exp(-1j*phase)*p, atol=1e-12)
        self.assertAlmostEqual(trans["unpolarized_fraction"], ((1-rs**2)**2+(1-rp**2)**2)/2)

    def test_heated_refracted_path(self):
        r = examples.solve("lens_path")
        passed, blocked, missed = r["refraction"]["displaced"]
        path = passed["path"]
        self.assertAlmostEqual(sum(s["length_m"] for s in path["segments"]), passed["internal_path_m"])
        self.assertGreater(path["optical_path_m"], 1.5*passed["internal_path_m"])
        self.assertNotIn("transmission", blocked)
        self.assertNotIn("transmission", missed)
        job = examples.load("lens_heat")
        job["refraction"]["path_optic"] = examples.load("lens_path")["refraction"]["path_optic"]
        with self.assertRaisesRegex(ValueError,"linear tetrahedra"):
            solve(job)

    def test_transverse_gradient(self):
        from os_physics._lens_trace import evaluate
        job = examples.load("lens_gradient")
        job.pop("thermal")
        job.pop("stress_optic")
        job.update(curvature_per_m=[0,0], pad_stops=[], gravity_m_s2=[0,0,0])
        spec = job.pop("refraction")
        x0, g, length, n = .002, 10., .005, 1.5
        spec.update(origins_m=[[x0,.001,-.001]], directions=[[0,0,1]])
        spec["path_optic"]["dn_per_K"] = .001
        result = solve(job)
        case = result["case"]
        case["delta_K"] = [g*(x-x0)/.001 for x, y, z in case["nodes_m"]]
        data = evaluate(case, result["fields"], result["surfaces"], **spec)["displaced"][0]
        # n cos(theta) = n0 for a transverse linear index ramp.
        q = g*length/n
        exit = data["hits"][1]
        self.assertAlmostEqual(exit["point_m"][0], x0+n/g*(np.cosh(q)-1), places=12)
        self.assertAlmostEqual(exit["direction"][0], n*np.sinh(q), places=11)
        self.assertAlmostEqual(data["internal_path_m"], n/g*np.sinh(q), places=12)
        self.assertAlmostEqual(data["path"]["optical_path_m"],
                               n*length/2+n*n/(4*g)*np.sinh(2*q), places=12)

    def test_gradient_limit(self):
        job = examples.load("lens_gradient")
        job["refraction"]["path_optic"]["dn_per_K"] = 0.
        def first():
            return solve(job)["refraction"]["displaced"][0]
        actual = first()
        job["refraction"]["gradient"] = False
        straight = first()
        for part in ("real", "imag"):
            np.testing.assert_allclose(actual["transmission"][part], straight["transmission"][part],
                                       atol=1e-11)
        self.assertAlmostEqual(actual["path"]["optical_path_m"], straight["path"]["optical_path_m"])

    def test_unilateral_thermal_seat(self):
        job = examples.load("lens_seat")
        result = solve(job)
        rows = result["contact"]["history"]
        self.assertEqual(solve(result["case"]), result["contact"])
        self.assertEqual(set(rows[1]["state"]), {"open"})
        for i in (0,2):
            self.assertGreater(rows[i]["resultants"][0]["force_N"][2], 0.)
            self.assertGreater(sum(rows[i]["conductance_W_K"]), sum(rows[1]["conductance_W_K"]))
        self.assertGreater(sum(rows[1]["heat_out_W"]), 0.)
        for row in rows:
            support = np.sum(row["structure"]["foundation_loads_N"], axis=0)
            force = np.sum(row["force_N"], axis=0)
            weight = 2200*result["volume_m3"]*9.81
            np.testing.assert_allclose(force+support, [0,0,weight], atol=1e-8)
            self.assertAlmostEqual(row["imbalance_J"], 0.)
            self.assertAlmostEqual(row["input_W"]-sum(row["friction_nodal_W"]), .23)
        optical = result["optical_history"]
        self.assertEqual([r["time_s"] for r in optical], [1.,2.,3.])
        self.assertEqual(optical[-1]["refraction"], result["refraction"])
        paths = [r["refraction"]["displaced"][0]["path"]["optical_path_m"] for r in optical]
        self.assertEqual(len(set(paths)), 3)

    def test_seat_open_gap_reference(self):
        job = examples.load("lens_seat")
        job.pop("stress_optic")
        job.pop("refraction")
        job.update(curvature_per_m=[0,0], gravity_m_s2=[0,0,0])
        job["material"]["alpha_per_K"] = 0.
        job["seat"]["moves_m"] = [[0,0,-1e-5]]*3
        result = solve(job)
        area = 3*(job["radius_m"]**2-job["clear_radius_m"]**2)
        for row in result["contact"]["history"]:
            self.assertAlmostEqual(sum(row["conductance_W_K"]), .005*area/2e-5)
        job["order"] = 2
        with self.assertRaisesRegex(ValueError, "heated P1"):
            solve(job)

    def test_quadratic_temperature_and_shear(self):
        from os_physics._lens_trace import evaluate
        job = examples.load("lens_gradient")
        spec = job.pop("refraction")
        spec.update(quadratic=True, origins_m=[[.002,.001,-.001]], directions=[[0,0,1]])
        job.pop("thermal")
        job.pop("stress_optic")
        job.update(curvature_per_m=[0,0], pad_stops=[], gravity_m_s2=[0,0,0])
        for order in (1,2):
            result = solve(dict(job, order=order))
            case, motion = result["case"], result["fields"]
            x = np.asarray(case["nodes_m"])
            L = job["thickness_m"]
            case["delta_K"] = (30*(x[:,2]/L)**2).tolist()

            def shear(points):
                u = np.zeros_like(points)
                u[:,0] = .02*points[:,1]*points[:,2]
                return u.tolist()

            motion["displacement_m"] = shear(x)
            if order == 2:
                motion["mid_displacement_m"] = shear(x[motion["mid_edges"]].mean(axis=1))
            beam = evaluate(case,motion,result["surfaces"],**spec)["displaced"][0]
            self.assertAlmostEqual(beam["path"]["optical_path_m"], L*1.5001, places=12)
            # 2 sigma_xy = 2 mu .02 z. Integrate the linear splitting exactly.
            phase = np.pi*3.5e-12*72e9/1.17*.02*L**2/2/532e-9
            matrix = beam["transmission"]
            self.assertAlmostEqual(matrix["imag"][1][0]/matrix["real"][0][0],
                                   np.tan(phase), places=10)

    def test_quadratic_normals(self):
        from os_physics._lens_trace import evaluate
        job = examples.load("lens_gradient")
        spec = job.pop("refraction")
        spec.update(quadratic=True, origins_m=[[.002,.001,-.001]], directions=[[0,0,1]])
        job.pop("thermal")
        job.pop("stress_optic")
        job.update(curvature_per_m=[0,0], pad_stops=[], gravity_m_s2=[0,0,0])
        result = solve(job)
        motion = result["fields"]
        x = np.asarray(result["case"]["nodes_m"])
        u = np.zeros_like(x)
        u[:,2] = .01*x[:,0]**2
        motion["displacement_m"] = u.tolist()
        beam = evaluate(result["case"],motion,result["surfaces"],**spec)["displaced"][0]
        self.assertEqual(beam["status"], "transmitted")
        for i, hit in enumerate(beam["hits"]):
            a,b,z = hit["point_m"]
            self.assertAlmostEqual(z, .005*i+.01*a*a, places=13)
            nx,ny,nz = hit["normal"]
            self.assertAlmostEqual(nx/nz, -.02*a, places=12)

    def test_quadratic_thermal_seat(self):
        job = examples.load("lens_seat")
        job["refraction"]["quadratic"] = True
        result = solve(job)
        self.assertEqual(set(result["contact"]["history"][1]["state"]), {"open"})
        paths = []
        for row in result["optical_history"]:
            rays = row["refraction"]["displaced"]
            self.assertEqual([r["status"] for r in rays], ["transmitted","blocked_back","miss"])
            paths.append(rays[0]["path"]["optical_path_m"])
        self.assertEqual(len(set(paths)), 3)

    def test_elastic_barrel(self):
        job = examples.load("lens_seat")
        job["seat"]["contact"].pop("interior_level")
        job["seat"]["barrel"] = dict(height_m=.006, layers=2, conductivity_W_mK=15.,
            capacity_J_m3K=2e6, initial_K=300., conductance_W_m2K=500.,
            material=dict(E_Pa=2e9,nu=.3,rho_kg_m3=2000.,alpha_per_K=1e-5))
        job["refraction"]["quadratic"] = True
        r = solve(job)
        self.assertEqual(solve(r["case"]),r["contact"])
        volume = 3*(.015**2-.01125**2)*.006
        self.assertAlmostEqual(sum(r["fields"]["volume_m3"]),r["volume_m3"]+volume,places=15)
        weight = 9.81*(2200*r["volume_m3"]+2000*volume)
        n = len(r["thermal"]["temperature_K"])
        for row, optical in zip(r["contact"]["history"],r["optical_history"]):
            fields = row["structure"]
            reaction = np.sum(fields["reaction_N"],axis=0)
            guide = np.sum(fields["foundation_loads_N"],axis=0)
            np.testing.assert_allclose(reaction+guide,[0.,0.,weight],atol=1e-8)
            self.assertAlmostEqual(row["imbalance_J"],0.)
            self.assertGreater(max(row["temperature_K"][n:]),300.)
            for state in ("reference","displaced"):
                self.assertEqual([b["status"] for b in optical["refraction"][state]],
                                 ["transmitted","blocked_barrel","miss"])
        first, opened, last = r["contact"]["history"]
        self.assertEqual(set(opened["state"]),{"open"})
        self.assertGreater(sum(opened["heat_out_W"]),0.)
        for row in (first,last):
            self.assertGreater(row["resultants"][0]["force_N"][2],0.)
            self.assertLess(np.mean(row["structure"]["displacement_m"][n:n+24],axis=0)[2],1e-6)

    def test_barrel_flange(self):
        job = examples.load("lens_seat")
        job["seat"]["sleeve"] = dict(
            contact=dict(job["seat"]["contact"], gap_m=2e-7, bath_K=299.),
            moves_m=[[1e-6,0,0], [0,0,0], [-1e-6,0,0]],
            rotation_rad=[[0,0,0], [0,0,0], [0,0,1e-5]], friction_fraction=.5)
        seat = job["seat"]
        seat["contact"].pop("interior_level")
        seat["sleeve"]["contact"].pop("interior_level")
        seat["barrel"] = dict(height_m=.006, layers=2, conductivity_W_mK=15.,
            capacity_J_m3K=2e6, initial_K=300., conductance_W_m2K=500.,
            material=dict(E_Pa=2e9,nu=.3,rho_kg_m3=2000.,alpha_per_K=1e-5))
        seat["sleeve"]["shell"] = dict(seat["barrel"], height_m=.002)
        job["refraction"]["origins_m"][2] = [.016,.0001,-.01]
        seat["flange"] = dict(contact={k:v for k,v in seat["contact"].items() if k != "bath_K"}, friction_fraction=.6)
        seat["flange"]["contact"]["mu"] = .02
        result = solve(job)
        self.assertEqual(solve(result["case"]), result["contact"])
        area = 3*(.017**2-.015**2)
        seat_volume = 3*(.017**2-.01125**2)*.006
        ids = np.array(result["case"]["structure"]["material_ids"])
        self.assertAlmostEqual(np.sum(np.array(result["fields"]["volume_m3"])[ids == 1]),
                               seat_volume, places=15)
        weight = 9.81*(2200*result["volume_m3"]+2000*(
            sum(result["fields"]["volume_m3"])-result["volume_m3"]))
        for i, row in enumerate(result["contact"]["history"]):
            self.assertAlmostEqual(row["imbalance_J"], 0.)
            force = np.sum(row["structure"]["reaction_N"], axis=0)
            force += np.sum(row["structure"]["foundation_loads_N"], axis=0)
            np.testing.assert_allclose(force, [0,0,weight], atol=1e-8)
            flange = row["resultants"][2]
            self.assertAlmostEqual(flange["area_m2"], area)
            self.assertAlmostEqual(flange["closed_m2"], 0. if i == 1 else area)
            if i == 1:
                self.assertEqual(flange["force_N"], [0.,0.,0.])
            else:
                self.assertLess(flange["force_N"][2], 0.)
                self.assertGreater(flange["slip_work_J"], 0.)
            ray = result["optical_history"][i]["refraction"]["displaced"][2]
            self.assertEqual(ray["status"], "blocked_barrel")

    def test_flange_needs_two_solids(self):
        job = examples.load("lens_seat")
        job["seat"]["flange"] = dict(contact={}, friction_fraction=.5)
        with self.assertRaisesRegex(ValueError, "flange"):
            solve(job)

    def test_radial_sleeve(self):
        job = examples.load("lens_seat")
        seat = job["seat"]
        seat["sleeve"] = dict(contact=dict(seat["contact"], gap_m=2e-7, bath_K=299.),
                              moves_m=[[1e-6,0,0], [0,0,0], [-1e-6,0,0]],
                              rotation_rad=[[0,0,0], [0,0,0], [0,0,1e-5]], friction_fraction=.5)
        for elastic in (False, True):
            if elastic:
                seat["contact"].pop("interior_level")
                seat["sleeve"]["contact"].pop("interior_level")
                seat["barrel"] = dict(height_m=.006, layers=2, conductivity_W_mK=15.,
                    capacity_J_m3K=2e6, initial_K=300., conductance_W_m2K=500.,
                    material=dict(E_Pa=2e9,nu=.3,rho_kg_m3=2000.,alpha_per_K=1e-5))
                seat["sleeve"]["shell"] = dict(seat["barrel"], height_m=.002)
                job["refraction"]["origins_m"][2] = [.016,.0001,-.01]
            r = solve(job)
            radius = job["radius_m"]
            sag = [k*radius**2/(1+np.sqrt(1-(k*radius)**2)) for k in job["curvature_per_m"]]
            height = job["thickness_m"]+sag[1]-sag[0]
            weight = 2200*r["volume_m3"]*9.81
            if elastic:
                volume = 3*((.017**2-radius**2)*height+(radius**2-.01125**2)*.006)
                self.assertAlmostEqual(sum(r["fields"]["volume_m3"]),r["volume_m3"]+volume,places=15)
                weight += 2000*volume*9.81
            for sign, row, optical in zip((1,0,-1), r["contact"]["history"], r["optical_history"]):
                sleeve = row["resultants"][1]
                self.assertAlmostEqual(sleeve["area_m2"], 24*radius*np.sin(np.pi/12)*height)
                self.assertEqual(np.sign(sleeve["force_N"][0]), sign)
                self.assertAlmostEqual(row["imbalance_J"], 0.)
                support = np.sum(row["structure"]["foundation_loads_N"],axis=0)
                if elastic:
                    support += np.sum(row["structure"]["reaction_N"],axis=0)
                    for key in ("reference","displaced"):
                        self.assertEqual([a["status"] for a in optical["refraction"][key]],
                                         ["transmitted","blocked_barrel","blocked_sleeve"])
                else:
                    support += np.sum(row["force_N"],axis=0)
                np.testing.assert_allclose(support,[0.,0.,weight],atol=1e-8)

    def test_sleeve_clearance(self):
        job = examples.load("lens_seat")
        job.pop("stress_optic")
        job.pop("refraction")
        job.update(curvature_per_m=[0,0], gravity_m_s2=[0,0,0])
        job["material"]["alpha_per_K"] = 0.
        seat = job["seat"]
        seat["moves_m"] = [[0,0,-1e-5]]*3
        seat["sleeve"] = dict(contact=dict(seat["contact"], gap_m=2e-5),
                              moves_m=[[0,0,0]]*3, friction_fraction=.5)
        contact = solve(job)["contact"]
        side = np.asarray(contact["patch_index"]) == 1
        area = 24*.015*np.sin(np.pi/12)*.005
        for row in contact["history"]:
            self.assertAlmostEqual(sum(np.asarray(row["conductance_W_K"])[side]), .005*area/3e-5)
        seat["sleeve"]["moves_m"] = []
        with self.assertRaisesRegex(ValueError, "sleeve"):
            solve(job)

    def test_reflected_plate_and_power(self):
        case = examples.load("lens_clamp")
        case.pop("stress_optic")
        case.update(order=1, curvature_per_m=[0.,0.], pad_forces_N=0,
                    gravity_m_s2=[0.,0.,0.], refraction=dict(
                        source="synthetic", index=1.5, reflections=True,
                        origins_m=[[.002,.001,-.001]]*2, directions=[[0,0,1],[.75,0,1]]))
        normal, oblique = solve(case)["refraction"]["displaced"]
        r1, r2 = [h["reflection"] for h in normal["hits"]]
        np.testing.assert_allclose(r1["real"], np.diag([-.2,-.2,0]), atol=1e-12)
        self.assertAlmostEqual(r2["unpolarized_fraction"], .96*.04)
        np.testing.assert_allclose(oblique["hits"][0]["reflection"]["direction"],
                                   [.6,0,-.8], atol=1e-12)
        for row in (normal, oblique):
            paths = [h["reflection"] for h in row["hits"]]+[row["transmission"]]
            self.assertAlmostEqual(sum(r["unpolarized_fraction"] for r in paths), 1.)

    def test_total_internal_reflection(self):
        from os_physics._lens_trace import _reflect
        ray = np.array([.8,0,.6])
        reflected, op = _reflect(ray, np.array([0.,0.,1.]), 1.5)
        y = np.array([0.,1.,0.])
        self.assertAlmostEqual((op @ y)[1], (.9-1j*np.sqrt(.44))/(.9+1j*np.sqrt(.44)))
        np.testing.assert_allclose(op.conj().T @ op, np.eye(3)-np.outer(ray,ray), atol=1e-12)
        np.testing.assert_allclose(reflected @ op, 0., atol=1e-12)

    def test_dispersive_ports(self):
        from os_physics import instrument
        job = examples.load("lens_gradient")
        job.pop("thermal")
        job.pop("stress_optic")
        job.update(curvature_per_m=[0,0], pad_stops=[], gravity_m_s2=[0,0,0])
        red = dict(wavelength_m=650e-9, index=1.4, ambient_index=1., dn_per_K=0., coefficient_per_Pa=0.)
        job["refraction"].update(origins_m=[[.002,.001,-.001]], directions=[[0,0,1]], dispersion=[red])
        result = solve(job)["refraction"]
        ports = []
        for row in [result, *result["spectrum"]]:
            port = instrument.lens_port(row, 0, jones_xyz=[[1,0],[0,0],[0,0]], power_W=2., plane_z_m=.006)
            n = row["index"]
            self.assertAlmostEqual(port["optical_path_m"], .002+n*.005, places=12)
            self.assertAlmostEqual(port["incident_W"], 2*(4*n/(1+n)**2)**2)
            ports.append(port)
        with self.assertRaisesRegex(ValueError, "wavelength"):
            instrument.combine(ports, wavelength_m=650e-9, source="synthetic", unitary=[])

    def test_first_ghost(self):
        case = examples.load("lens_clamp")
        case.pop("stress_optic")
        case.update(order=1, curvature_per_m=[0.,0.], pad_forces_N=0,
                    gravity_m_s2=[0.,0.,0.], refraction=dict(
                        source="synthetic", index=1.5, reflections=True, return_plane_z_m=-.001,
                        origins_m=[[.002,.001,-.001]], directions=[[0,0,1]]))
        a,b = solve(case)["refraction"]["displaced"][0]["returns"]
        self.assertAlmostEqual(a["optical_path_m"], .002)
        self.assertAlmostEqual(b["optical_path_m"], .002+3*case["thickness_m"])
        self.assertAlmostEqual(b["unpolarized_fraction"], .96**2*.04)
        np.testing.assert_allclose(b["real"], np.diag([.192,.192,0]), atol=1e-12)

    def test_return_block(self):
        job = examples.load("lens_seat")
        job["seat"]["contact"].pop("interior_level")
        job["seat"]["barrel"] = dict(height_m=.006, layers=2, conductivity_W_mK=15.,
            capacity_J_m3K=2e6, initial_K=300., conductance_W_m2K=500.,
            material=dict(E_Pa=2e9,nu=.3,rho_kg_m3=2000.,alpha_per_K=1e-5))
        job["refraction"].update(origins_m=[[.0045,.001,-.01]], directions=[[.5,0,1]],
                                 reflections=True, return_plane_z_m=-.01)
        first = solve(job)["refraction"]["displaced"][0]["returns"][0]
        self.assertEqual(first["status"], "blocked_barrel")
        self.assertGreater(first["point_m"][2], -.006)

    def test_gradient_return_port(self):
        from os_physics import instrument
        job = examples.load("lens_gradient")
        job["refraction"].update(reflections=True, return_plane_z_m=-.01, return_orders=3)
        ref = solve(job)["refraction"]
        returns = ref["displaced"][0]["returns"]
        self.assertEqual(len(returns), 4)
        self.assertTrue(all(r["status"] == "returned" for r in returns))
        self.assertTrue(all(r["path"]["segments"] for r in returns[1:]))
        s = np.cross(ref["directions"][0], [0,0,1])
        s /= np.linalg.norm(s)
        port = instrument.lens_port(ref, 0, return_index=1, power_W=1.,
                                    jones_xyz=[[x,0] for x in s])
        self.assertAlmostEqual(port["point_m"][2], -.01)
        self.assertGreater(port["optical_path_m"], .03)
        self.assertAlmostEqual(port["incident_W"], .037, delta=.003)
        self.assertGreater(len(ref["displaced"][0]["returns"][1]["path"]["segments"]), 1)
        with self.assertRaisesRegex(ValueError, "align"):
            instrument.lens_returns(ref, 0, power_W=1., jones_xyz=[[x,0] for x in s])

    def test_coherent_plate(self):
        from os_physics import instrument
        case = examples.load("lens_clamp")
        case.pop("stress_optic")
        case.update(order=1, curvature_per_m=[0.,0.], pad_forces_N=0,
                    gravity_m_s2=[0.,0.,0.], refraction=dict(
                        source="synthetic", index=1.5, reflections=True, return_plane_z_m=-.001,
                        return_orders=5, transmission_plane_z_m=.01, origins_m=[[.002,.001,-.001]], directions=[[0,0,1]],
                        path_optic=dict(wavelength_m=500e-9, coefficient_per_Pa=0.,
                                        max_difference_Pa=1.e6)))
        launch = dict(power_W=1., jones_xyz=[[1,0],[0,0],[0,0]])
        for cycles in (30000,30000.5):
            case["refraction"]["path_optic"]["wavelength_m"] = 3*case["thickness_m"]/cycles
            ref = solve(case)["refraction"]
            returns = ref["displaced"][0]["returns"]
            self.assertEqual(len(returns),6)
            for i, row in enumerate(returns[1:]):
                self.assertAlmostEqual(row["optical_path_m"], .002+3*(i+1)*case["thickness_m"])
                self.assertAlmostEqual(row["real"][0][0], .192*.04**i, places=14)
            power = instrument.lens_returns(ref, 0, **launch)
            z = 1 if cycles == 30000 else -1
            through = instrument.lens_transmissions(ref, 0, **launch)
            self.assertEqual(through["transmission_indices"], list(range(6)))
            amplitude = .96*(1-(.04*z)**6)/(1-.04*z)
            self.assertAlmostEqual(through["incident_W"], amplitude**2, places=13)
            self.assertAlmostEqual(through["incoherent_W"]+power["incoherent_W"], 1., places=13)
            expected = -.2+.192*z*(1-(.04*z)**5)/(1-.04*z)
            self.assertAlmostEqual(power["incident_W"], expected**2, places=14)
            modes = dict(profiles=np.stack((np.eye(6),np.zeros((6,6))),axis=-1),area_m2=[1.]*6)
            split = instrument.lens_returns(ref, 0, spatial_modes=modes, **launch)
            self.assertAlmostEqual(split["incident_W"], power["incoherent_W"])
        case["refraction"]["return_orders"] = 0
        with self.assertRaisesRegex(ValueError,"return_orders"):
            solve(case)
