import unittest
import numpy as np

from os_physics import examples, instrument, solve


def plate():
    case = examples.load("lens_clamp")
    case.pop("stress_optic")
    case.update(order=1, curvature_per_m=[0.,0.], pad_forces_N=0,
                gravity_m_s2=[0.,0.,0.], refraction=dict(
                    source="synthetic", index=1.5, reflections=True, return_plane_z_m=-.001,
                    return_orders=2, transmission_plane_z_m=.01, external_mirror=True,
                    origins_m=[[.002,.001,-.001]], directions=[[0,0,1]],
                    path_optic=dict(wavelength_m=500e-9, coefficient_per_Pa=0.,
                                    max_difference_Pa=1.e6)))
    return case


class Reentry(unittest.TestCase):
    def test_plate_series(self):
        case = plate()
        for cycles in (30000., 30000.5):
            case["refraction"]["path_optic"]["wavelength_m"] = 3*case["thickness_m"]/cycles
            ref = solve(case)["refraction"]
            data = ref["displaced"][0]
            self.assertEqual(len(data["reentries"]), 3)
            for i, visit in enumerate(data["reentries"]):
                self.assertEqual([h["patch"] for h in visit["hits"]], ["front","back"])
                for j, row in enumerate(visit["upstream"]):
                    self.assertAlmostEqual(row["real"][0][0], -.96**2*.04**(i+j), places=14)
                    self.assertAlmostEqual(row["optical_path_m"], .027+.015*(i+j))
                emitted = sum(r["unpolarized_fraction"] for r in visit["upstream"]+visit["downstream"])
                self.assertAlmostEqual(emitted, visit["unpolarized_fraction"]*(1-.96*.04**5), places=13)
            out = instrument.lens_reentries(ref, 0, power_W=1., jones_xyz=[[1,0],[0,0],[0,0]])
            self.assertEqual(out["reentry_indices"], [[i,j] for i in range(3) for j in range(3)])
            z = 1 if cycles == 30000 else -1
            self.assertAlmostEqual(out["incident_W"], (.96*(1+.04*z+.04**2))**4, places=13)
            self.assertAlmostEqual(out["incoherent_W"], (.96**2*(1+.04**2+.04**4))**2)
            self.assertAlmostEqual(out["jones_xyz"][0][0], -1.)

    def test_walkoff(self):
        case = plate()
        case["refraction"].update(directions=[[.1,0.,1.]], transmission_plane_z_m=.04)
        data = solve(case)["refraction"]["displaced"][0]
        visit = data["reentries"][0]
        self.assertGreater(visit["direction"][0], 0.)
        self.assertLess(visit["direction"][2], 0.)
        self.assertAlmostEqual(visit["hits"][0]["point_m"][0]-data["hits"][1]["point_m"][0], .007)
        case["refraction"]["transmission_plane_z_m"] = .1
        visit = solve(case)["refraction"]["displaced"][0]["reentries"][0]
        self.assertEqual(visit["status"], "miss")
        self.assertEqual(visit["upstream"], [])
        case["refraction"].pop("transmission_plane_z_m")
        with self.assertRaisesRegex(ValueError, "external_mirror"):
            solve(case)

    def test_thermal_gradient(self):
        case = examples.load("lens_gradient")
        case["refraction"].update(reflections=True, return_plane_z_m=-.01,
                                  transmission_plane_z_m=.01, external_mirror=True)
        visit = solve(case)["refraction"]["displaced"][0]["reentries"][0]
        self.assertGreater(len(visit["path"]["segments"]), 1)
        self.assertEqual(visit["upstream"][0]["status"], "transmitted")
        self.assertGreater(visit["upstream"][0]["optical_path_m"], visit["optical_path_m"])

    def test_finite_cavity(self):
        case = plate()
        case["refraction"].update(mirror_bounces=3, max_visits=39)
        ref = solve(case)["refraction"]
        visits = ref["displaced"][0]["reentries"]
        self.assertEqual(len(visits), 3+9+27)
        self.assertEqual(visits[-1]["orders"], [2,2,2])
        self.assertAlmostEqual(visits[3]["upstream"][0]["optical_path_m"], .037)
        self.assertEqual(visits[0]["downstream"][0]["mirror_action"], "reflected")
        self.assertEqual(visits[-1]["downstream"][0]["mirror_action"], "truncated")
        kwargs = dict(power_W=1., jones_xyz=[[1,0],[0,0],[0,0]])
        # Integer round-trip cycles in glass and air, -1 per mirror bounce.
        r = -.2+.96*.2*(1+.04)
        t = .96*(1+.04+.04**2)
        for prompt in (False, True):
            out = instrument.lens_reentries(ref, 0, **kwargs, include_returns=prompt)
            self.assertEqual(len(out["reentry_indices"]), 117+3*prompt)
            self.assertEqual(out["reentry_indices"][-1], [2,2,2,2])
            self.assertAlmostEqual(out["incident_W"], (r*prompt+t*t*(-1+r-r*r))**2, places=13)
        case["refraction"]["max_visits"] = 38
        with self.assertRaisesRegex(ValueError, "max_visits"):
            solve(case)

    def test_finite_aperture(self):
        case = plate()
        case["refraction"].update(mirror_bounces=3, mirror_radius_m=.0035, directions=[[.1,0.,1.]])
        data = solve(case)["refraction"]["displaced"][0]
        self.assertEqual(len(data["reentries"]), 1)
        self.assertEqual(data["transmissions"][0]["mirror_action"], "reflected")
        self.assertEqual(data["transmissions"][1]["mirror_action"], "escaped")
        self.assertEqual(data["reentries"][0]["downstream"][0]["mirror_action"], "escaped")

    def test_mirror_options(self):
        for opt in (dict(max_visits=True), dict(mirror_bounces=0), dict(mirror_radius_m=-1.),
                    dict(external_mirror=False, mirror_bounces=2)):
            case = plate()
            case["refraction"].update(opt)
            with self.assertRaisesRegex(ValueError, "external_mirror"):
                solve(case)

    def test_dispersed_cavity(self):
        case = plate()
        row = dict(wavelength_m=.01/20000.5, index=1.5, ambient_index=1.,
                   dn_per_K=0., coefficient_per_Pa=0.)
        case["refraction"].update(mirror_bounces=2, dispersion=[row])
        ref = solve(case)["refraction"]["spectrum"][0]
        out = instrument.lens_reentries(ref, 0, power_W=1., jones_xyz=[[1,0],[0,0],[0,0]],
                                        include_returns=True)
        # Glass round trip = 30000.75 cycles. Air half-cycle cancels mirror sign.
        z = -1j
        r = -.2+.96*.2*z*(1+.04*z)
        t = .96*(1+.04*z+.04**2*z**2)
        self.assertAlmostEqual(out["incident_W"], abs(r+t*t*z*(1+r))**2, places=8)

    def test_mirror_heat_and_signed_flux(self):
        case = plate()
        case["refraction"].update(mirror_bounces=3, mirror_absorptance=.36)
        ref = solve(case)["refraction"]
        kwargs = dict(power_W=1., jones_xyz=[[1,0],[0,0],[0,0]])
        for coherent in (False, True):
            out = instrument.lens_cavity(ref, 0, coherent=coherent, **kwargs)
            # Independent plate series. A power series adds individual
            # powers, whereas the amplitude series retains mirror signs.
            if coherent:
                r = -.2+.96*.2*(1+.04)
                t = .96*(1+.04+.04**2)
                m = -.8
                exponent = 2
            else:
                r = .04+.96**2*.04*(1+.04**2)
                t = .96**2*(1+.04**2+.04**4)
                m = .64
                exponent = 1
            total = 1+r*m+(r*m)**2
            incident = (t*total)**exponent
            upstream = (r+t*t*m*total)**exponent
            truncated = (t*(r*m)**3)**exponent
            self.assertAlmostEqual(out["absorbed_W"], .36*incident, places=13)
            self.assertAlmostEqual(sum(h["absorbed_W"] for h in out["incident"]["rays"]), .36*incident)
            self.assertAlmostEqual(out["incident"]["flux_xyz_W"][2], incident)
            self.assertAlmostEqual(out["reflected"]["flux_xyz_W"][2], -.64*incident)
            self.assertAlmostEqual(out["upstream"]["flux_xyz_W"][2], -upstream)
            self.assertAlmostEqual(out["truncated"]["power_W"], truncated)
            self.assertAlmostEqual(out["residual_W"], 1-.36*incident-upstream-truncated)
            self.assertEqual(out["residual_W"] < 0, coherent)
            legacy = instrument.lens_reentries(ref, 0, include_returns=True, **kwargs)
            self.assertAlmostEqual(legacy["incident_W" if coherent else "incoherent_W"], upstream)

    def test_mirror_limits(self):
        case = plate()
        for a in (-.1, True, 1.001):
            case["refraction"]["mirror_absorptance"] = a
            with self.assertRaisesRegex(ValueError, "mirror_absorptance"):
                solve(case)
        case["refraction"].update(mirror_absorptance=1., max_visits=1,
                                  directions=[[.1,0,1]], mirror_radius_m=.0035)
        ref = solve(case)["refraction"]
        kwargs = dict(power_W=2., jones_xyz=[[0,0],[1,0],[0,0]])
        out = instrument.lens_cavity(ref, 0, **kwargs)
        self.assertEqual(out["reflected"]["paths"], 0)
        self.assertEqual(out["escaped"]["paths"], 2)
        self.assertEqual(out["incident"]["paths"], 1)
        self.assertEqual(out["absorbed_W"], out["incident"]["power_W"])
        self.assertGreater(out["escaped"]["power_W"], 0.)
        with self.assertRaisesRegex(ValueError, "coincident"):
            instrument.lens_cavity(ref, 0, coherent=True, **kwargs)

    def test_tilted_mirror_feedback(self):
        case = plate()
        case["refraction"].update(mirror_absorptance=.36, mirror_bounces=2)
        mirror = examples.load("solid")
        mirror.pop("delta_K")
        mirror.update(frame="cell", fixed=[0,1,4,5,9,10,11],
                      nodes_m=[[0,0,.01],[.01,0,.01],[0,.01,.01],[0,0,.02]])
        launch = dict(ray=0, power_W=1., jones_xyz=[[1,0],[0,0],[0,0]])
        options = dict(mirror=mirror, triangles=[[0,1,2]], reference_K=300., launches=[launch],
                       network=dict(links=[[i,3,.01] for i in range(3)], fixed_K={3:300.}),
                       tolerance_W=1e-10)
        out = instrument.mirror_feedback(case, **options)
        b = out["budgets"][0]
        self.assertAlmostEqual(sum(out["thermal"]["sink_W"]), b["absorbed_W"], places=10)
        self.assertGreater(out["history"][1]["mismatch_W"], 1e-5)
        self.assertLess(out["history"][-1]["mismatch_W"], 1e-10)
        np.testing.assert_allclose(np.subtract(out["thermal"]["temperature_K"], 300),
                                   np.array(out["retraced_W"])*100, atol=1e-8)
        x = mirror["nodes_m"]+np.asarray(out["solid"]["displacement_m"])
        for ray in b["incident"]["rays"]:
            np.testing.assert_allclose(ray["mirror_hit"]["weights"] @ x[:3], ray["point_m"], atol=1e-15)
        theta = np.arctan2(x[1,2]-x[0,2], x[1,0]-x[0,0])
        self.assertGreater(theta, 1e-4)
        visit = out["refraction"]["displaced"][0]["reentries"][0]
        np.testing.assert_allclose(visit["direction"], [np.sin(2*theta),0,-np.cos(2*theta)], atol=1e-14)
        self.assertAlmostEqual(visit["optical_path_m"], .0035+x[0,2]+.002*np.tan(theta), places=14)
        self.assertGreater(visit["hits"][0]["point_m"][0], .002)
        with self.assertRaisesRegex(ValueError, "unresolved"):
            instrument.mirror_feedback(case, **options, max_iterations=1)

    def test_mirror_surface_miss(self):
        case = plate()
        panel = [[[0,0,.012],[.001,0,.012],[0,.001,.012]]]
        case["refraction"].update(mirror_surface=dict(reference_m=panel, displaced_m=panel))
        ref = solve(case)["refraction"]
        out = instrument.lens_cavity(ref, 0, power_W=1., jones_xyz=[[1,0],[0,0],[0,0]])
        self.assertEqual(out["incident"]["paths"], 0)
        self.assertEqual(out["escaped"]["paths"], 3)
        self.assertAlmostEqual(out["escaped"]["power_W"], .96**2*(1+.04**2+.04**4))

    def test_external_spot(self):
        case = plate()
        case["refraction"].update(mirror_absorptance=1.)
        mirror = examples.load("solid")
        mirror.pop("delta_K")
        mirror.update(frame="cell", fixed=[0,1,4,9,10,11],
                      nodes_m=[[0,0,.01],[.005,0,.01],[0,.005,.01],[0,0,.02]])
        spot = dict(x_edges_m=[.001,.002,.003,.005], y_edges_m=[.001,.0015], z_m=-.001,
                    directions=[0,0,1], jones_xyz=[[1,0],[0,0],[0,0]], source="synthetic",
                    frame="cell", wavelength_m=500e-9, irradiance_W_m2=[[1e6,0,5e5]],
                    subdivisions=2)
        out = instrument.spot_feedback(
            case, spot=spot, mirror=mirror, triangles=[[0,1,2]], reference_K=300.,
            network=dict(links=[[i,3,.05] for i in range(3)], fixed_K={3:300.}), tolerance_W=1e-10)
        data = out["spot"]
        # Last pixel straddles x+y=5 mm. Half the subpixel centers miss.
        t = .96**2*(1+.04**2+.04**4)
        np.testing.assert_allclose(data["pixel_W"], [[.5,0,.5]])
        np.testing.assert_allclose(data["absorbed_W"], [[.5*t,0,.25*t]])
        np.testing.assert_allclose(data["escaped_W"], [[0,0,.25*t]])
        self.assertAlmostEqual(sum(out["thermal"]["sink_W"]), .75*t)
        np.testing.assert_allclose(sum(np.array(data[k+"_W"]) for k in
                                       ("absorbed","escaped","upstream","truncated","residual")),
                                   data["pixel_W"])
        spot.pop("irradiance_W_m2")
        spot["pixel_W"] = data["pixel_W"]
        sampled = instrument.lens_spot(case, **spot)
        self.assertEqual(len(sampled["launches"]), 8)
        self.assertEqual(sampled["pixels_yx"], data["pixels_yx"])
        self.assertEqual(case["refraction"]["origins_m"], [[.002,.001,-.001]])
        with self.assertRaisesRegex(ValueError, "frame"):
            instrument.lens_spot(case, **dict(spot, frame="other"))


class JointTransient(unittest.TestCase):
    def setUp(self):
        self.case = plate()
        self.case["refraction"].update(mirror_absorptance=.36, mirror_bounces=2)
        mirror = examples.load("solid")
        mirror.pop("delta_K")
        mirror.update(frame="cell", fixed=[0,1,4,5,9,10,11],
                      nodes_m=[[0,0,.01],[.01,0,.01],[0,.01,.01],[0,0,.02]])
        launch = dict(ray=0, power_W=1., jones_xyz=[[1,0],[0,0],[0,0]])
        self.n = 4+147
        self.options = dict(mirror=mirror, triangles=[[0,1,2]], reference_K=300., launches=[launch],
                            network=dict(links=[[0,4,.01]], initial_K=[300.]*self.n,
                                         capacity_J_K=[.02]*self.n, path_energy=True),
                            tolerance_W=1e-10)

    def test_pulse_exchange_and_retrace(self):
        out = instrument.mirror_transient(self.case, times_s=[0.,1.,3.], launch_scale=[1.,0.],
                                          **self.options)
        hot, dark = out["steps"]
        self.assertEqual(out["lens_offset"], 4)
        self.assertGreater(hot["history"][1]["mismatch_W"], 1e-6)
        self.assertGreater(hot["absorbed_J"], .34)
        self.assertEqual(dark["absorbed_J"], 0.)
        # Equal capacities. The coupled pair has sum and difference modes
        # with backward Euler factors 1 and 1/(1+2 G dt / C).
        total = difference = 0.
        for dt, row in zip((1., 2.), out["steps"]):
            q = dt*row["retraced_W"][0]/.02
            total += q
            difference = (difference+q)/(1+dt)
            heat = row["thermal"]
            np.testing.assert_allclose(np.asarray(heat["temperature_K"])[[0,4]],
                                       300+.5*np.array([total+difference,total-difference]),
                                       rtol=0, atol=5e-9)
            ledger, = heat["intervals"]
            self.assertAlmostEqual(ledger["stored_J"], row["absorbed_J"], places=10)
            self.assertAlmostEqual(ledger["paths"]["link_J"][0], dt*.01*difference, places=10)
            self.assertGreater(row["lens"]["surfaces"]["front"]["sag_rms_m"], 1e-10)
        self.assertEqual(dark["thermal"]["history_K"][0], hot["thermal"]["temperature_K"])
        # Rebuild the trace from both converged solids independently.
        mirror = self.options["mirror"]
        x = np.asarray(mirror["nodes_m"])
        moved = x+hot["solid"]["displacement_m"]
        panel = dict(reference_m=[x[:3].tolist()], displaced_m=[moved[:3].tolist()])
        lens = dict(self.case, refraction=dict(self.case["refraction"], mirror_surface=panel))
        visit = hot["refraction"]["displaced"][0]["reentries"][0]
        cold = solve(lens)["refraction"]["displaced"][0]["reentries"][0]
        self.assertGreater(abs(visit["optical_path_m"]-cold["optical_path_m"]), 1e-10)
        lens["delta_K"] = (np.asarray(hot["thermal"]["temperature_K"][4:])-300).tolist()
        self.assertEqual(solve(lens)["refraction"], hot["refraction"])

    def test_bulk_loss_centroid_and_reverse_pass(self):
        from os_physics.lens_clamp import geometry

        lens = self.case
        length = lens["thickness_m"]
        lens["refraction"].update(index=1., absorption_per_m=float(np.log(2)/length))
        ref = solve(lens)["refraction"]
        launch, = self.options["launches"]
        row = instrument.lens_cavity(ref, **launch)
        # Half passes through each way. Mirror absorbs 36% of the first half.
        self.assertAlmostEqual(row["absorbed_W"], .18)
        self.assertAlmostEqual(row["upstream"]["power_W"], .16)
        self.assertAlmostEqual(row["lens_absorbed_W"], .66)
        self.assertAlmostEqual(row["residual_W"], 0.)
        x, *_ = geometry("cell", lens["radius_m"], length, lens["shape"],
                         [0.,0.], lens["clear_radius_m"], 1)
        z = length*(1/np.log(2)-1)
        np.testing.assert_allclose(np.array(row["lens_power_W"]) @ x,
                                   [.002*.66,.001*.66,.5*z+.16*(length-z)], atol=1e-14)
        with self.assertRaisesRegex(ValueError, "incoherent"):
            instrument.lens_cavity(ref, coherent=True, **launch)

    def test_multimaterial_mirror_with_lens_heating(self):
        mirror = self.options["mirror"]
        mirror["nodes_m"].append([.01,.01,.02])
        mirror["tetrahedra"].append([1,2,3,4])
        mirror["materials"].append(dict(E_Pa=90e9, nu=.2, alpha_per_K=1e-5))
        mirror["material_ids"].append(1)
        net = self.options["network"]
        net.update(links=[[0,5,.01],[1,4,.02]], initial_K=[300.]*(self.n+1),
                   capacity_J_K=[.02]*(self.n+1))
        self.case["refraction"]["absorption_per_m"] = 100.
        row, = instrument.mirror_transient(self.case, times_s=[0.,1.], **self.options)["steps"]
        self.assertGreater(row["lens_absorbed_J"], .5)
        self.assertGreater(row["mirror_absorbed_J"], .2)
        self.assertGreater(row["thermal"]["temperature_K"][4], 300.)
        self.assertAlmostEqual(row["thermal"]["intervals"][0]["stored_J"],
                               row["mirror_absorbed_J"]+row["lens_absorbed_J"], places=9)
        # Finite internal orders leave the residual in the glass.
        budget, = row["budgets"]
        self.assertTrue(0 < budget["residual_W"] < 2e-8)
        np.testing.assert_allclose(row["retraced_W"][5:], budget["lens_power_W"])

    def test_jacket_stop_restart(self):
        n = self.n
        self.case["refraction"].update(absorption_per_m=100., return_orders=1, mirror_bounces=1)
        rates, inlet = [.02,0.,.04], [299.,290.,298.]
        stream = dict(source="synthetic", nodes=[n,n+1], capacity_rate_W_K=rates, inlet_K=inlet)
        self.options["network"].update(links=[[0,n,.01],[4,n+1,.03]], initial_K=[300.]*(n+2),
                                       capacity_J_K=[.02]*(n+2), coolant_streams=[stream])
        out = instrument.mirror_transient(self.case, auxiliary_nodes=2, times_s=[0,1,3,4],
                                          launch_scale=[1,0,0], **self.options)
        self.assertEqual(out["auxiliary_offset"], n)
        state = np.full(4,300.)
        for dt, rate, supply, row in zip([1.,2.,1.], rates, inlet, out["steps"]):
            # Independent four-control-volume balance, directed advection.
            matrix = np.array([[.01,0,-.01,0],[0,.03,0,-.03],
                               [-.01,0,.01+rate,0],[0,-.03,-rate,.03+rate]])
            ids = [0,4,n,n+1]
            load = np.asarray(row["retraced_W"])[ids]
            np.testing.assert_array_equal(load[2:], 0.)
            state = np.linalg.solve(matrix+np.eye(4)*.02/dt,
                                    state*.02/dt+load+[0.,0.,rate*supply,0.])
            np.testing.assert_allclose(np.asarray(row["thermal"]["temperature_K"])[ids],
                                       state, rtol=0., atol=1e-8)
            ledger, = row["thermal"]["intervals"]
            pickup = rate*dt*(state[-1]-supply)
            self.assertAlmostEqual(sum(ledger["coolant_J"][0]), pickup, places=9)
            self.assertAlmostEqual(row["absorbed_J"], ledger["stored_J"]+pickup, places=9)
        self.assertEqual(stream["capacity_rate_W_K"], rates)

    def test_jacket_mixed_inlets(self):
        feed = dict(source="a", mass_rate_kg_s=[0.,1e-5], inlet_K=298.)
        stream = dict(source="mixed", nodes=[self.n], inventory_kg=[1e-5],
                      feeds=[feed,dict(feed, source="b", inlet_K=[300.,306.])],
                      fluid=dict(source="toy", csv_text="T_K,cp_J_kgK\n280,4000\n320,4000"))
        self.options["network"].update(initial_K=[300.]*(self.n+1),
                                       capacity_J_K=[.02]*self.n+[0.], coolant_streams=[stream])
        self.case["refraction"].update(return_orders=1, mirror_bounces=1)
        cold, mixed = instrument.mirror_transient(self.case, auxiliary_nodes=1, times_s=[0,1,2],
                                                  launch_scale=[0,0], **self.options)["steps"]
        self.assertAlmostEqual(cold["thermal"]["temperature_K"][-1], 300.)
        self.assertAlmostEqual(mixed["thermal"]["temperature_K"][-1], 300.+4/3)
        feed["mass_rate_kg_s"] = [1e-5]
        with self.assertRaisesRegex(ValueError, "per interval"):
            instrument.mirror_transient(self.case, auxiliary_nodes=1, times_s=[0,1,2], **self.options)

    def test_background_and_input_errors(self):
        load = [0.]*(self.n-1)+[.01]
        row, = instrument.mirror_transient(self.case, times_s=[0.,2.], launch_scale=[0.],
                                           extra_power_W=[load], **self.options)["steps"]
        self.assertAlmostEqual(row["background_J"], .02)
        self.assertAlmostEqual(row["thermal"]["temperature_K"][-1], 301.)
        self.assertEqual(row["applied_J"], 0.)
        for data in (dict(launch_scale=[1.,2.]), dict(extra_power_W=[[0.]*4])):
            with self.assertRaises(ValueError):
                instrument.mirror_transient(self.case, times_s=[0.,1.], **self.options, **data)
        with self.assertRaisesRegex(ValueError, "unresolved"):
            instrument.mirror_transient(self.case, times_s=[0.,1.], max_iterations=1, **self.options)

    def test_opposed_complex_waves(self):
        # Analytic pair of circular states on tilted axes. One pixel
        # has net backflow, another is a standing wave, one is dark.
        from scipy.constants import mu_0, c
        d = np.array([.6,0,.8])
        amplitude = np.sqrt(mu_0*c/1.e-6)
        e = amplitude*np.array([.8,1j,-.6])
        h = amplitude*np.array([-1j*.8,1.,1j*.6])/(mu_0*c)
        a = np.array([[1.,.5j],[0.,1.]])[...,None]
        b = np.array([[0.,1.],[0.,1j]])[...,None]

        def pairs(x):
            return np.stack((x.real,x.imag), axis=-1).tolist()

        data = dict(x_edges_m=[0,.001,.002], y_edges_m=[0,.001,.002], z_m=-.001,
                    directions=d, electric_V_m=pairs((a+b)*e), magnetic_A_m=pairs((a-b)*h),
                    source="synthetic", frame="cell", wavelength_m=500e-9)
        sample = instrument.lens_field(self.case, **data)
        np.testing.assert_allclose(sample["pixel_W"], [[.8,.2],[0.,.8]])
        np.testing.assert_allclose(sample["reverse_pixel_W"], [[0.,.8],[0.,.8]], atol=1e-15)
        np.testing.assert_allclose(sample["net_pixel_W"], [[.8,-.6],[0.,0.]], atol=1e-15)
        self.assertLess(sample["closure_W"], 1e-14)
        self.assertAlmostEqual(sample["net_W"], .2)
        state = sample["launches"][1]["jones_xyz"]
        np.testing.assert_allclose(state, pairs(1j*e/np.linalg.norm(e)), atol=1e-15)
        data["directions"] = [0.,0.,1.]
        with self.assertRaisesRegex(ValueError, "transverse"):
            instrument.lens_field(self.case, **data)

    def test_field_to_transient(self):
        from scipy.constants import mu_0, c
        z = mu_0*c
        a = np.sqrt(2*z/1e-6)
        sample = instrument.lens_field(self.case, x_edges_m=[.0015,.0025],
            y_edges_m=[.0005,.0015], z_m=-.001, directions=[0,0,1],
            electric_V_m=[[[[a,0],[0,0],[0,0]]]], magnetic_A_m=[[[[0,0],[a/z,0],[0,0]]]],
            source="synthetic", frame="cell", wavelength_m=500e-9)
        options = dict(self.options, launches=sample["launches"])
        row, = instrument.mirror_transient(sample["lens"], times_s=[0.,1.], **options)["steps"]
        self.assertAlmostEqual(sample["launch_W"], 1.)
        self.assertAlmostEqual(row["absorbed_J"], .348667434, places=8)

    def test_aperture_flux_registration(self):
        def grid(v):
            return [[[v,0.],[v,0.]], [[v,0.],[v,0.]]]
        # An analytic inclined wave, 3:4 transverse to z flux.
        packet = dict(status="propagated", method="vector_half_space", source="synthetic",
                      plane=dict(ex=grid(0), ey=grid(2), n=1, dx_nm=2000, dy_nm=1000,
                                 wavelength_nm=500, field_unit_v_m=1),
                      H_A_m=dict(x=grid(-4), y=grid(0), z=grid(3)), ez_V_m=grid(0),
                      origin_nm=[-1000,-500], output_z_nm=100000, flux_z_W_m2=[[4,4],[4,4]])
        options = dict(frame="cell", translation_m=[.002,.001,-.0011])
        result = instrument.aperture_spot(self.case, packet, **options)
        rays = result["lens"]["refraction"]
        np.testing.assert_allclose(rays["origins_m"][0], [.001999,.0009995,-.001])
        np.testing.assert_allclose(rays["origins_m"][-1], [.002001,.0010005,-.001])
        np.testing.assert_allclose(rays["directions"][0], [.6,0,.8])
        self.assertAlmostEqual(result["launch_W"]/1e-12, 32.)
        packet["flux_z_W_m2"] = [[-4,-4],[-4,-4]]
        with self.assertRaisesRegex(ValueError, "disagrees"):
            instrument.aperture_spot(self.case, packet, **options)
        packet["H_A_m"]["x"] = grid(4)
        with self.assertRaisesRegex(ValueError, "backflow"):
            instrument.aperture_spot(self.case, packet, **options)
