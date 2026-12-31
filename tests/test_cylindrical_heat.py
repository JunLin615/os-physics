import unittest

import numpy as np

from os_physics import quadratic_heat as heat


def sector(ring=False):
    counts, width, offset = ((4, 7), 2*np.pi, .21) if ring else ((1, 3), 1., 0.)
    # R=2 m, one radian by one metre. Two faces against six.
    nodes, cells, patches = [], [], []
    for count, apex in zip(counts, (0., 3.)):
        start = len(nodes)
        for theta in np.linspace(-width/2, width/2, count+1)+(offset if apex else 0.):
            nodes.extend([[2*np.cos(theta), 2*np.sin(theta), z] for z in (0., 1.)])
        tip = len(nodes)
        faces = []
        for j in range(start, tip-2, 2):
            if not ring:
                if j == start:
                    nodes.append([apex, 0., .5])
            else:
                angle = np.arctan2(*np.add(nodes[j], nodes[j+2])[1::-1])
                nodes.append([apex*np.cos(angle), apex*np.sin(angle), .5])
            for face in ([j, j+2, j+3], [j, j+3, j+1]):
                if apex:
                    face.reverse()
                faces.append(face)
                cells.append([len(nodes)-1, *face])
        patches.append(faces)
    xyz = np.array(nodes)
    pressure = dict(signed_Pa=(2*xyz[:, 2]-1).tolist(), slope_W_m2K_Pa=4., background_W_m2K=1.)
    return dict(nodes_m=xyz, tetrahedra=cells, material_ids=[0]*len(cells),
                conductivity_W_mK=[2.], reference_K=300.,
                contacts=[dict(nonmatching=True, faces=patches[0], other=patches[1],
                               h_W_m2K=pressure, cylinder=dict(origin_m=[0., 0., 0.],
                               axis=[0., 0., 1.], radial=[1., 0., 0.], radius_m=2.))])


class Cylinder(unittest.TestCase):
    def test_weighted_jump(self):
        model = sector()
        def matrix(contacts):
            return heat._operators(**dict(model, contacts=contacts), fluxes=[], baths=[],
                                   generation_W_m3=0., capacity_J_m3K=None)
        K, _, _, links, _, edges, *_ = matrix(model["contacts"])
        C = K - matrix([])[0]
        indices, audit, flow = links[0]
        self.assertAlmostEqual(audit["area_m2"], 2.)
        self.assertAlmostEqual(audit["pressed_m2"], 1.)
        self.assertAlmostEqual(audit["pressure_integral_N"], .5)
        self.assertAlmostEqual(audit["conductance_W_K"], 4.)
        # Prescribe z² on A only. Check P2 flow and energy against the
        # integrals of h z² and h z⁴, h=1+4 max(2z-1,0).
        z = model["nodes_m"][:, 2]
        jump = np.r_[z, z[np.asarray(edges)].mean(axis=1)]**2
        jump[np.r_[np.arange(len(z)), np.asarray(edges)[:, 0]] >= 5] = 0.
        def integral(k):
            return 2*(1/(k+1)+8*(1-.5**(k+2))/(k+2)-4*(1-.5**(k+1))/(k+1))
        self.assertAlmostEqual(jump @ C @ jump, integral(4), places=12)
        self.assertAlmostEqual((flow*jump[indices]).sum(), integral(2), places=12)
        np.testing.assert_allclose(C @ np.ones(len(jump)), 0., atol=1e-13)

    def test_thermal_cycle(self):
        model = sector()
        contact = model["contacts"][0]
        off = dict(contact, h_W_m2K=dict(signed_Pa=[-1.]*len(model["nodes_m"]), slope_W_m2K_Pa=4.))
        result = heat.solve(**model, times_s=[0., 1., 2.], initial_K=300., capacity_J_m3K=[5.],
                            generation_W_m3=[3.]*2+[0.]*6, loads=[dict(contacts=[off]), {}])
        cold, hot = result["history"]
        self.assertEqual(cold["contact_W"], [0.])
        self.assertGreater(hot["contact_W"][0], 0.)
        for row in (cold, hot):
            self.assertAlmostEqual(row["storage_W"], row["input_W"])
        cells = model["nodes_m"][model["tetrahedra"]][2:]
        volumes = np.linalg.det(cells[:, 1:]-cells[:, :1])/6
        self.assertAlmostEqual(5*volumes @ result["moments"]["cell_mean_K"][2:], hot["contact_W"][0])

    def test_full_ring(self):
        model = sector(ring=True)
        model.update(initial_K=300., capacity_J_m3K=[5.], times_s=[0., 1.],
                     generation_W_m3=[3.]*8+[0.]*14)
        def solve(angle):
            model["contacts"][0]["cylinder"]["radial"] = [np.cos(angle), np.sin(angle), 0.]
            row = heat.solve(**model)["history"][0]
            coverage = row["contact_coverage"]["0"]
            for key, value in (("area_m2", 4*np.pi), ("pressed_m2", 2*np.pi),
                               ("pressure_integral_N", np.pi), ("conductance_W_K", 8*np.pi)):
                self.assertAlmostEqual(coverage[key], value)
            for side in ("a", "b"):
                np.testing.assert_allclose(coverage["covered_fraction_"+side], 1.)
            return row["contact_W"][0]
        self.assertAlmostEqual(solve(0.), solve(.77), places=11)

    def test_structural_front(self):
        from os_physics import surface_contact
        model = sector()
        spec = model.pop("contacts")[0]
        structure = dict(frame="bench", nodes_m=model["nodes_m"][:5].tolist(),
                         tetrahedra=model["tetrahedra"][:2], materials=[dict(E_Pa=1e9, nu=0.)],
                         material_ids=[0, 0], fixed=list(range(15)))
        patch = dict(faces=spec["faces"], kn_Pa_m=1e6, kt_Pa_m=1e6, mu=0.)
        steps = [dict(support_m=[[1e-6, 0., 0.]], rotation_rad=[[0., a, 0.]])
                 for a in (0., -2e-6)]
        for level in (None, 0):
            solid = surface_contact.solve(structure, [dict(patch, interior_level=level)], steps)

            def law(k, frame="bench"):
                return heat.surface_pressure(solid, frame=frame, patch_index=0, step=k,
                                             kn_Pa_m=1e6, slope_W_m2K_Pa=4.)

            loads = [dict(contacts=[dict(spec, h_W_m2K=law(k))]) for k in (0, 1)]
            cold, hot = heat.solve(**model, times_s=[0., 1., 2.], initial_K=300.,
                                   capacity_J_m3K=[5.], generation_W_m3=[3.]*2+[0.]*6,
                                   loads=loads)["history"]
            self.assertEqual(cold["contact_W"], [0.])
            self.assertGreater(hot["contact_W"][0], 0.)
            audit = hot["contact_coverage"]["0"]
            self.assertAlmostEqual(audit["pressed_m2"], 1.)
            self.assertAlmostEqual(audit["pressure_integral_N"], np.sin(.5))
            self.assertAlmostEqual(audit["conductance_W_K"], 4*np.sin(.5))
            self.assertEqual(audit["source"]["step"], 1)
            self.assertAlmostEqual(hot["storage_W"], hot["input_W"])
            with self.assertRaisesRegex(ValueError, "frame"):
                law(0, "other")
            wrong = dict(spec, h_W_m2K=law(1), faces=spec["faces"][::-1])
            with self.assertRaisesRegex(ValueError, "align"):
                heat.solve(**model, contacts=[wrong])

    def test_bad_chart(self):
        model = sector()
        spec = model["contacts"][0]
        spec["cylinder"]["radial"] = [-1., 0., 0.]
        row = heat.solve(**model, initial_K=300., times_s=[0., 1.],
                         capacity_J_m3K=[5.])["history"][0]
        self.assertAlmostEqual(row["contact_coverage"]["0"]["area_m2"], 2.)
        spec["cylinder"]["radius_m"] = 2.01
        with self.assertRaisesRegex(ValueError, "tolerance"):
            heat.solve(**model)

    def test_expanding_support(self):
        model = dict(sector(),times_s=[0.,1.,2.],initial_K=300.,
                     capacity_J_m3K=[5.],generation_W_m3=[3.]*2+[0.]*6)
        spec = model["contacts"][0]
        spec.pop("h_W_m2K")
        structure = dict(frame="bench",nodes_m=model["nodes_m"][:5].tolist(),
                         tetrahedra=model["tetrahedra"][:2],
                         materials=[dict(E_Pa=1e9,nu=0.,alpha_per_K=1e-6)],
                         material_ids=[0,0],fixed=[i for i in range(15) if i%3 or i==12])
        patch = dict(faces=spec["faces"],kn_Pa_m=1e6,kt_Pa_m=1e6,mu=0.)
        args = dict(thermal=model,structure=structure,patch=patch,steps=[{},{}],
                    vertex_indices=list(range(5)),frame="bench",slope_W_m2K_Pa=.1)
        with self.assertRaisesRegex(RuntimeError,"unresolved"):
            heat.feedback(**args,max_iterations=1)
        a,b = heat.feedback(**args)["history"]
        for row in (a,b):
            self.assertLessEqual(row["mismatch_K"],1e-7)
            self.assertAlmostEqual(row["imbalance_W"],0.)
            self.assertGreater(row["contact_W"][0],0.)
        self.assertGreater(b["contact_W"][0],a["contact_W"][0])
        for row in (a,b):
            audit = row["contact_coverage"]["0"]
            self.assertAlmostEqual(audit["pressure_integral_N"],
                                   row["mechanical"]["resultants"][0]["clipped_normal_N"][0]*-1)
        structure["materials"][0]["alpha_per_K"] = 0.
        cold = heat.feedback(**args)["history"][-1]
        self.assertEqual(cold["contact_W"],[0.])
        np.testing.assert_allclose(cold["temperature_K"][:5],301.2)


class Curved(unittest.TestCase):
    def case(self):
        model = sector()
        contact, = model.pop("contacts")
        contact.pop("h_W_m2K")
        contact.pop("nonmatching")
        model.pop("conductivity_W_mK")
        material = dict(E_Pa=1e8, nu=.2, k_W_mK=2., capacity_J_m3K=5., alpha_per_K=1e-6)
        return dict(model, **contact, materials=[material], frame="bench",
                    fixed=[i for i in range(42) if i%3 or i//3 in (4, 13)],
                    times_s=[0, 1, 2], initial_K=300., kn_Pa_m=1e6, slope_W_m2K_Pa=.1,
                    steps=[dict(generation_W_m3=[3.]*2+[0.]*6)]*2)

    def test_distorted_volume(self):
        from os_physics import curved_contact
        from itertools import combinations
        v = np.vstack((np.zeros(3), np.eye(3)))
        x = np.vstack((v, v[list(combinations(range(4), 2))].mean(axis=1)))
        # x = xi + 4a xi eta. det = 1 + 4a eta.
        x[7, 0] += .2
        K, _, L, H, M, sources, vol = curved_contact._bulk(
            x, np.arange(10)[None], self.case()["materials"], [0], 5)
        self.assertAlmostEqual(vol[0], 1.2/6)
        self.assertAlmostEqual(M.sum(), 1.)
        self.assertAlmostEqual(sources.sum(), .2)
        self.assertAlmostEqual(x[:, 0] @ H @ x[:, 0], .4)
        np.testing.assert_allclose(K @ (x.ravel()*1e-6), L[0].sum(axis=1), atol=1e-12)

    def test_two_sided(self):
        from os_physics import curved_contact
        model = self.case()
        for level in (0, 1):
            r = curved_contact.solve(**model, interior_level=level)
            self.assertAlmostEqual(r["area_m2"], 2.)
            self.assertGreater(r["trace_mismatch_m"], 0.)
            left = np.r_[np.arange(5), 14+np.flatnonzero(np.array(r["mid_edges"])[:, 0] < 5)]
            a, b = r["history"]
            self.assertGreater(b["contact_W"], a["contact_W"])
            self.assertGreater(a["contact_W"], 0.)
            for row in (a, b):
                self.assertAlmostEqual(row["imbalance_W"], 0.)
                self.assertAlmostEqual(row["conductance_W_K"], .1*row["pressure_integral_N"])
                reaction = np.asarray(row["reaction_N"])
                np.testing.assert_allclose(reaction[left].sum(axis=0),
                                           -np.array(row["force_on_a_N"]), atol=1e-9)
                np.testing.assert_allclose(np.cross(r["nodes_m"], reaction).sum(axis=0),
                                           -np.array(row["contact_couple_N_m"]), atol=1e-9)
                u = np.array(row["displacement_m"])
                self.assertGreater(np.linalg.norm(u[5:14]), 0.)
                self.assertGreater(np.linalg.norm(u[:5]), 0.)
            if level == 0:
                count = len(a["signed_Pa"])
            else:
                self.assertEqual(len(a["signed_Pa"]), count*4)
        model["steps"][1] = dict(gap_m=1e-4)
        self.assertEqual(curved_contact.solve(**model)["history"][1]["contact_W"], 0.)
        with self.assertRaisesRegex(RuntimeError, "unresolved"):
            curved_contact.solve(**model, max_iterations=1)

    def split(self):
        model = self.case()
        nodes = model["nodes_m"][[0, 1, 2, 3, 4, 5, 6, 11, 12, 13]]
        other = [[8, 7, 5], [6, 8, 5]]
        first, second = model["faces"]
        extra = dict(faces=[second], other=other[1:], cylinder=model["cylinder"],
                     kn_Pa_m=2e6, slope_W_m2K_Pa=.4)
        return dict(model, nodes_m=nodes, material_ids=[0]*4,
                    tetrahedra=model["tetrahedra"][:2]+[[9, *f] for f in other],
                    faces=[first], other=other[:1], additional_contacts=[extra],
                    fixed=list(range(3*(10+18))),
                    baths=[dict(faces=[[4, 0, 1]], h_W_m2K=2., bath_K=[310., 290.])],
                    steps=[dict(preload_Pa=[1., 2.]),
                           dict(preload_Pa=1., gap_m=[0., 1e-5])])

    def test_partition_and_bath(self):
        from os_physics import curved_contact
        model = self.split()
        out = curved_contact.solve(**model)
        np.testing.assert_allclose(out["bath_conductance_W_K"], [2.])
        a, b = out["history"]
        for step in (a, b):
            self.assertAlmostEqual(step["storage_W"], -step["bath_W"][0])
            self.assertAlmostEqual(step["imbalance_W"], 0.)
            for key in ("contact_W", "conductance_W_K", "pressed_m2"):
                self.assertAlmostEqual(step[key], sum(c[key] for c in step["contacts"]))
        self.assertGreater(a["storage_W"], 0.)
        self.assertLess(b["storage_W"], 0.)
        self.assertAlmostEqual(a["conductance_W_K"], .9)
        self.assertAlmostEqual(b["conductance_W_K"], .1)
        self.assertEqual(b["contacts"][1]["contact_W"], 0.)
        model["baths"][0]["faces"] = model["faces"]
        with self.assertRaisesRegex(ValueError, "used once"):
            curved_contact.solve(**model)

    def test_curved_bath(self):
        from os_physics import curved_contact
        model = self.split()
        model["baths"][0]["faces"] = [[4, 2, 0]]
        def area(order):
            out = curved_contact.solve(**model, volume_order=order)
            return out["bath_conductance_W_K"][0]/2
        self.assertGreater(area(5), np.sin(1.)*2)
        self.assertAlmostEqual(area(5), area(9), places=7)

    def test_common_rotation(self):
        from os_physics import curved_contact
        model = self.case()
        model.update(steps=[dict(preload_Pa=2.)], times_s=[0, 1])
        base = curved_contact.solve(**model, common_point=True)
        x = np.array(base["nodes_m"])
        rigid = np.cross([1e-6, -2e-6, 3e-6], x)+[1e-6, 0., -1e-6]
        model["steps"][0]["fixed_m"] = rigid.ravel()[model["fixed"]]
        moved = curved_contact.solve(**model, common_point=True)
        a, b = base["history"][0], moved["history"][0]
        self.assertGreater(base["trace_mismatch_m"], .01)
        np.testing.assert_allclose(a["signed_Pa"], b["signed_Pa"], atol=1e-10, rtol=0.)
        np.testing.assert_allclose(np.add(a["displacement_m"], rigid),
                                   b["displacement_m"], atol=1e-15, rtol=0.)
        np.testing.assert_allclose(np.cross(x, b["reaction_N"]).sum(axis=0), 0., atol=1e-9)
        np.testing.assert_allclose(b["contact_couple_N_m"], 0., atol=1e-13)

    def test_friction_cycle(self):
        from os_physics import curved_contact
        model = self.split()
        out = curved_contact.solve(**model)
        left = np.r_[np.arange(5), 10+np.flatnonzero(np.array(out["mid_edges"])[:, 0] < 5)]
        steps = []
        for motion, pressure in zip((.5, 2., -1., -1., -1.), (2000., 2000., 2000., 0., 2000.)):
            u = np.zeros_like(out["nodes_m"])
            u[left, 2] = motion*1e-6
            steps.append(dict(fixed_m=u.ravel(), preload_Pa=pressure))
        model.update(mu=.5, kt_Pa_m=1e9, heat_fraction_a=.3, steps=steps,
                     times_s=np.arange(6), baths=[], common_point=True)
        history = curved_contact.solve(**model)["history"]
        x = np.asarray(out["nodes_m"])
        _, _, expand = curved_contact._geometry(model["nodes_m"], model["tetrahedra"])
        mass = curved_contact._bulk(x, expand(model["tetrahedra"]), model["materials"],
                                    model["material_ids"], 5)[4]
        old = np.full(len(x), 300.)
        for row, shear, heat in zip(history, (500., 1000., -1000., 0., 0.), (0., .001, .001, 0., 0.)):
            self.assertAlmostEqual(row["force_on_a_N"][2], -shear)
            self.assertAlmostEqual(row["friction_W"], heat)
            self.assertAlmostEqual(row["friction_a_W"], heat*.3)
            stored = mass @ np.subtract(row["temperature_K"], old)
            self.assertAlmostEqual(stored[left].sum()+row["contact_W"], heat*.3)
            old = row["temperature_K"]
            self.assertAlmostEqual(row["storage_W"], heat)
            self.assertAlmostEqual(row["contacts"][1]["friction_W"], 0.)
            self.assertAlmostEqual(row["imbalance_W"], 0.)
        with self.assertRaisesRegex(ValueError, "friction"):
            curved_contact.solve(**dict(model, kt_Pa_m=0.))

    def test_free_sliding_equilibrium(self):
        from os_physics import curved_contact
        model = self.case()
        fixed = np.asarray(model["fixed"])
        support = np.where((fixed//3 < 5) & (fixed%3 == 2), 5e-6, 0.)
        model.update(mu=.2, kt_Pa_m=1e6, common_point=True,
                     steps=[dict(preload_Pa=2., fixed_m=support), dict(preload_Pa=2.)])
        out = curved_contact.solve(**model)
        for row in out["history"]:
            self.assertGreater(row["friction_W"], 0.)
            np.testing.assert_allclose(np.cross(out["nodes_m"], row["reaction_N"]).sum(axis=0),
                                       0., atol=1e-8)
            self.assertAlmostEqual(row["storage_W"], row["friction_W"])

    def test_imported_edges(self):
        from os_physics import curved_contact
        model = self.split()
        xyz = model["nodes_m"]
        corner = (xyz[0]+xyz[4])/2
        # Bow one planar edge by 0.15 m in the radial direction.
        # Integrated area loss = 0.5 * 0.15 * integral(4t(1-t),0,1).
        edge = dict(edge=[4, 0], point_m=corner+.075*xyz[0])
        baseline = curved_contact.solve(**model)
        out = curved_contact.solve(**model, curved_edges=[edge])
        self.assertAlmostEqual(out["bath_conductance_W_K"][0], 2*.95)
        self.assertNotAlmostEqual(sum(out["cell_volume_m3"]), sum(baseline["cell_volume_m3"]))
        for row in out["history"]:
            self.assertAlmostEqual(row["imbalance_W"], 0.)
        with self.assertRaisesRegex(ValueError, "once"):
            curved_contact.solve(**model, curved_edges=[edge, dict(edge, edge=[0, 4])])
        with self.assertRaisesRegex(ValueError, "conflicts"):
            curved_contact.solve(**model, curved_edges=[dict(edge, edge=[0, 2])])

    def test_spring_work(self):
        from os_physics import curved_contact
        model = self.split()
        out = curved_contact.solve(**model)
        left = np.r_[np.arange(5), 10+np.flatnonzero(np.array(out["mid_edges"])[:, 0] < 5)]
        u = np.zeros_like(out["nodes_m"])
        u[left, 2] = 2e-6
        model.update(mu=.5, kt_Pa_m=1e9, times_s=[0., .25, 2.],
                     steps=[dict(preload_Pa=[2000., 0.], fixed_m=u.ravel()), {}])
        first, last = curved_contact.solve(**model)["history"]
        for row in first, last:
            e = row["energy"]
            for k in e:
                self.assertAlmostEqual(e[k], sum(c["energy"][k] for c in row["contacts"]))
            self.assertAlmostEqual(e["shear_work_J"], e["shear_change_J"]+e["friction_J"]
                                   +e["shear_reset_J"]+e["shear_defect_J"])
        e = first["energy"]
        self.assertAlmostEqual(e["normal_spring_J"], 2.)
        self.assertAlmostEqual(e["normal_work_J"], 4.)
        self.assertAlmostEqual(e["shear_spring_J"], .0005)
        self.assertAlmostEqual(e["shear_work_J"], .002)
        self.assertAlmostEqual(e["shear_defect_J"], .0005)
        self.assertAlmostEqual(e["friction_J"], .001)
        self.assertAlmostEqual(first["friction_W"], .004)
        self.assertAlmostEqual(last["energy"]["normal_defect_J"], 2.)
        self.assertAlmostEqual(last["energy"]["shear_reset_J"], .0005)
        self.assertAlmostEqual(last["friction_W"], 0.)

    def test_switch_refinement(self):
        from os_physics import curved_contact
        model = self.split()
        out = curved_contact.solve(**model)
        left = np.r_[np.arange(5), 10+np.flatnonzero(np.array(out["mid_edges"])[:, 0] < 5)]
        u = np.zeros_like(out["nodes_m"])
        u[left, 2] = 4e-6
        model.update(mu=.5, kt_Pa_m=1e9, times_s=[0., 1., 2., 3.],
                     steps=[dict(preload_Pa=[p, 0.], fixed_m=i*u.ravel(), generation_W_m3=i)
                            for i, p in enumerate((-2000., 2000., -2000.))])
        bath = model["baths"][0]
        bath["bath_K"] = [300., 310., 290.]
        rows = curved_contact.solve(**model, event_refinements=4, max_step_s=.5)["history"]
        for key, when in (("closing_samples", 1.5), ("opening_samples", 2.5)):
            event, = [row for row in rows if row[key]]
            self.assertEqual(len(event[key]), out["contact_samples"][0])
            self.assertLessEqual(event["start_s"], when)
            self.assertGreaterEqual(event["time_s"], when)
            self.assertEqual(event["time_s"]-event["start_s"], .5/16)
        self.assertGreater(sum(row["energy"]["friction_J"] for row in rows), 0.)
        # Rebuild an explicit schedule without rejected trials.
        model["times_s"] = [0.]+[r["time_s"] for r in rows]
        model["steps"] = [dict(preload_Pa=[np.interp(t, [0,1,2,3], [0,-2000,2000,-2000]), 0.],
                               generation_W_m3=r["interval"], fixed_m=max(0., t-1)*u.ravel())
                          for r in rows for t in [r["time_s"]]]
        bath["bath_K"] = [bath["bath_K"][r["interval"]] for r in rows]
        replay = curved_contact.solve(**model)["history"]
        for row, direct in zip(rows, replay, strict=True):
            self.assertAlmostEqual(row["imbalance_W"], 0.)
            self.assertAlmostEqual(row["energy"]["friction_J"], direct["energy"]["friction_J"])
            np.testing.assert_allclose(row["temperature_K"], direct["temperature_K"], rtol=0., atol=1e-11)
            np.testing.assert_allclose(row["shear_on_b_Pa"], direct["shear_on_b_Pa"], atol=1e-10)
