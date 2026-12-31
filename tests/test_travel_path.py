import unittest

import numpy as np

from os_physics import examples, layer_contact


def crossing():
    job = examples.load("analysis/layer_contact")
    job.update(holes=[], shape=[1,1], carry_friction=True, allow_detach=True,
               footprints={"cap": dict(shape=[2,1])},
               travel_m=[{"cap":[x,0]} for x in (-.08, .08)], travel_substeps=2)
    job["stages"] = [{}, {}]
    job["thermal"]["times_s"] = [0, 1, 5]
    job["fixtures"] = [dict(face=[name, side], fixed_axes=[0,1,2])
                       for name in ("cap","base","pad") for side in ("z+","z-")]
    job["interfaces"][1]["preload_Pa"] = 1e5
    return job


class TravelPath(unittest.TestCase):
    def test_between_open_ends(self):
        job = crossing()
        out = layer_contact.solve(**job)
        rows = out["summary"]
        np.testing.assert_allclose([r["time_s"] for r in rows], np.arange(1,5.1,.5))
        np.testing.assert_allclose([r["overlap_m2"][1] for r in rows],
                                   np.array([0,0,0,8,16,8,0,0,0])*1e-4, atol=1e-16)
        work = rows[-1]["seats"][1]["cumulative_slip_work_J"]
        self.assertAlmostEqual(work, 2*.0008*2e4*(.02-2e4/1e11))
        for stage in out["stages"]:
            for field in stage["material_work_J"].values():
                self.assertAlmostEqual(sum(field), stage["summary"][0]["seats"][1]["cumulative_slip_work_J"])
            self.assertAlmostEqual(stage["result"]["history"][0]["imbalance_J"], 0.)
        last = out["stages"][-1]
        self.assertAlmostEqual(sum(last["result"]["history"][0]["friction_nodal_W"]), 0.)
        self.assertAlmostEqual(sum(sum(s["result"]["history"][0]["friction_nodal_W"])*.5
                                   for s in out["stages"][1:]), work)

    def test_ramp(self):
        job = crossing()
        job["stages"][1]["moves"] = [dict(face=["cap","z+"], translation_m=[0,0,1e-6])]
        out = layer_contact.solve(**job)
        self.assertEqual(out["summary"][4]["input_stage"], 1)
        self.assertEqual(out["stages"][4]["case"]["steps"][0]["prescribed_m"][2][1], 5e-7)

    def test_project_reversed_diagonal(self):
        from os_physics._seat_transfer import project
        from os_physics.overlap import TRIANGLE_RULE
        a,b,c,d = np.array([[0.,0.],[1.,0.],[1.,1.],[0.,1.]])
        old = np.array([[a,b,c],[a,d,c]])
        new = np.array([[a,b,d],[d,c,b]])
        samples = (TRIANGLE_RULE @ new).reshape(-1,2)
        # A jump in traction on x=y. Each half carries a different vector.
        shear = np.repeat([[2.,0.],[0.,4.]], 3, axis=0)
        mapped, audit = project(old, shear, samples, np.full(6, 1/6))
        np.testing.assert_allclose(mapped.sum(axis=0)/6, [1,2])
        np.testing.assert_allclose(samples.T @ mapped/6, [[2/3,2/3],[1/3,4/3]])
        self.assertAlmostEqual(audit["retained_m2"], 1.)

    def test_partial_projection(self):
        job = crossing()
        job.update(project_shear=True, travel_substeps=None,
                   travel_m=[{}, {"cap":[.01,0]}, {"cap":[.02,0]}],
                   stages=[{}, {}, {}])
        job["thermal"]["times_s"] = [0,1,2,3]
        row = layer_contact.solve(**job)["summary"][-1]
        p = row["friction_history"][1]["projection"]
        self.assertAlmostEqual(p["retained_m2"], .0008)
        self.assertAlmostEqual(p["retained_N"][0], -16.)
        np.testing.assert_allclose(p["error_first_Nm"], 0., atol=1e-14)
        self.assertAlmostEqual(row["seats"][1]["slip_work_J"], .16)

    def test_entry_work(self):
        job = crossing()
        job.update(trace_entry=True, travel_substeps=None,
                   travel_m=[{"cap":[-.04,0]}, {"cap":[-.02,0]}])
        out = layer_contact.solve(**job)
        row = out["summary"][-1]
        history = row["friction_history"][1]
        self.assertAlmostEqual(history["entered_m2"], .0008)
        self.assertEqual(history["carried_m2"], 0.)
        work = .0008*2e4*(.01-2e4/1e11)
        self.assertAlmostEqual(row["seats"][1]["slip_work_J"], work)
        last = out["stages"][-1]
        self.assertAlmostEqual(4*sum(last["result"]["history"][0]["friction_nodal_W"]), work)
        for field in last["material_work_J"].values():
            self.assertAlmostEqual(sum(field), work)
        combined = layer_contact.solve(**job, project_shear=True, trace_exit=True, trace_normal=True)
        self.assertAlmostEqual(combined["summary"][-1]["seats"][1]["slip_work_J"], work)

    def test_last_entry(self):
        footprint = dict(origin_m=[0.,0.], size_m=[1.,1.], holes=[[[.25,.25],[.75,.75]]])
        for sign in (-1,1):
            xy = np.array([[.9,.9],[.9,.1],[.9,.25]])
            if sign < 0:
                xy = 1-xy
            np.testing.assert_allclose(layer_contact._residence(xy, [sign*.8,0], footprint),
                                       [1,1,1])
            np.testing.assert_allclose(layer_contact._residence(xy[:1], [sign*.8]*2, footprint),
                                       [.15/.8])

    def test_partial_normal(self):
        job = crossing()
        job.update(trace_entry=True, trace_normal=True, travel_substeps=None,
                   travel_m=[{}, {}, {}],
                   stages=[{}, dict(moves=[dict(face=["cap","z-"], translation_m=[4e-6,0,1e-6])]),
                           dict(moves=[dict(face=["cap","z-"], translation_m=[4e-6,4e-6,0])])])
        job["thermal"]["times_s"] = [0,1,2,3]
        out = layer_contact.solve(**job)
        # Separation: 200 kPa*t = 20 kPa*(1-t). Reclosure starts sliding at once.
        losses = [.0016*1e4*2e-6*10/11, .0016*1e4*1.8e-6]
        for work, step in zip(losses, out["stages"][1:]):
            self.assertAlmostEqual(step["summary"][0]["seats"][1]["slip_work_J"], work, places=12)
            row = step["result"]["history"][0]
            self.assertAlmostEqual(sum(row["friction_nodal_W"]), work, places=12)
        self.assertAlmostEqual(sum(out["stages"][-1]["material_work_J"]["lower"]), sum(losses))

    def test_entry_derivative(self):
        from os_physics.surface_contact import _travel_law
        def evaluate(x):
            return _travel_law(np.array([[0.,0.,1.]]), np.ones(1), x, np.zeros((1,3)),
                               np.array([[0.,0.,1.]]), np.array([[3.],[2.],[.5],[0.],[0.]]),
                               np.ones(1), True)[0]
        for x in (np.array([[.2,.1,-1.]]), np.array([[2.,1.,-1.]])):
            for e in np.eye(3):
                a, b = evaluate(x+1e-6*e), evaluate(x-1e-6*e)
                delta = (a[1]-b[1])[0]
                delta[2] += a[0][0]-b[0][0]
                np.testing.assert_allclose(-delta/2e-6, evaluate(x)[2][0] @ e, atol=1e-9)

    def test_departure_heat(self):
        job = crossing()
        job.update(trace_entry=True, trace_exit=True, travel_substeps=None,
                   travel_m=[{}, {"cap":[.08,0], "pad":[.02,0], "base":[.02,0]}])
        out = layer_contact.solve(**job)
        step = out["stages"][-1]
        row = step["result"]["history"][0]
        expected = .0016*2e4*(.02-2e4/1e11)
        self.assertEqual(out["summary"][-1]["overlap_m2"][1], 0.)
        self.assertAlmostEqual(row["resultants"][1]["exit_work_J"], expected)
        self.assertAlmostEqual(row["resultants"][1]["cumulative_slip_work_J"], expected)
        self.assertAlmostEqual(row["imbalance_J"], 0.)
        self.assertAlmostEqual(4*sum(row["friction_nodal_W"]), expected)
        for values in step["material_work_J"].values():
            self.assertAlmostEqual(sum(values), expected)
        from os_physics import solve
        self.assertEqual(solve(step["case"]), step["result"])

    def test_depart_partial_and_empty_seat(self):
        job = crossing()
        job.update(trace_entry=True, trace_exit=True, travel_substeps=None,
                   travel_m=[{"base":[-.08,0], "cap":[.02,0]},
                             {"base":[-.08,0], "cap":[.02,-.08]}])
        job["friction_heat_to_faces"] = [0., .25]
        step = layer_contact.solve(**job)["stages"][-1]
        row = step["result"]["history"][0]
        expected = .0008*2e4*(.02-2e4/1e11)
        self.assertAlmostEqual(row["resultants"][1]["exit_work_J"], expected)
        start, end = step["case"]["metadata"]["layer_nodes"]["cap"]
        self.assertAlmostEqual(4*sum(row["friction_nodal_W"][start:end]), .25*expected)
        self.assertAlmostEqual(4*sum(row["friction_nodal_W"]), expected)

    def test_shared_turn_and_relative_chord(self):
        job = crossing()
        job.update(trace_entry=True, trace_exit=True, trace_normal=True, travel_substeps=None,
                   travel_m=[{}, {}], yaw_rad=[{}, dict(base=.31, pad=.31, cap=.31)])
        job["footprints"]["cap"].update(size_m=[.02,.02], origin_m=[.01,.01])
        step = layer_contact.solve(**job)["stages"][-1]
        self.assertAlmostEqual(step["summary"][0]["seats"][1]["slip_work_J"], 0.)
        job["yaw_rad"][1]["cap"] = .51
        step = layer_contact.solve(**job)["stages"][-1]
        result = step["result"]
        top = np.array(result["patch_index"]) == 1
        radii = np.linalg.norm(np.array(result["sample_m"])[top,:2]-.02, axis=1)
        lengths = 2*np.sin(.1)*radii
        work = 2e4*np.array(result["weight_m2"])[top] @ np.maximum(0., lengths-2e-7)
        self.assertAlmostEqual(step["summary"][0]["seats"][1]["slip_work_J"], work)
        self.assertAlmostEqual(4*sum(result["history"][0]["friction_nodal_W"]), work)

    def test_rotating_clock(self):
        job = crossing()
        # A square centered inside the seat first crosses at cosθ+sinθ=1.25.
        job["footprints"]["cap"].update(size_m=[.032,.032], origin_m=[.004,.004])
        job.update(travel_m=[{},{}], yaw_rad=[{},dict(cap=np.pi/2)], yaw_scans=10)
        result = layer_contact.solve(**job)
        f = np.arcsin(1.25/np.sqrt(2))*2/np.pi-.5
        np.testing.assert_allclose([r["time_s"] for r in result["summary"]],
                                   1+4*np.array([0,f/2,f,.5,1-f,1-f/2,1]))
        self.assertLess(result["summary"][3]["overlap_m2"][1],.032**2)

    def test_partial_turn(self):
        job = crossing()
        job.update(trace_entry=True, trace_exit=True, travel_m=[{}, {}],
                   yaw_rad=[{}, dict(cap=np.pi/4)])
        out = layer_contact.solve(**job)
        self.assertAlmostEqual(out["summary"][1]["yaw_rad"]["cap"], np.pi/8)
        last = out["summary"][-1]
        self.assertAlmostEqual(last["overlap_m2"][1], .0016*2*(np.sqrt(2)-1))
        self.assertGreater(last["seats"][1]["exit_work_J"], 0.)
        self.assertAlmostEqual(sum(out["stages"][-1]["material_work_J"]["upper"]),
                               last["seats"][1]["cumulative_slip_work_J"])

    def test_rotating_shear_moments(self):
        job = crossing()
        job.update(project_shear=True, travel_substeps=None, stages=[{}, {}, {}],
                   travel_m=[{}, {"cap":[.001,0]}, {"cap":[0,.001]}],
                   yaw_rad=[{}, {}, dict(base=np.pi/2, pad=np.pi/2, cap=np.pi/2)])
        job["thermal"]["times_s"] = [0,1,2,3]
        job["footprints"]["cap"].update(size_m=[.02,.02], origin_m=[.01,.01])
        row = layer_contact.solve(**job)["summary"][-1]
        audit = row["friction_history"][1]["projection"]
        self.assertEqual(audit["coordinates"], "current_world_xy")
        np.testing.assert_allclose(audit["retained_N"], [0.,-8.], atol=1e-12)
        np.testing.assert_allclose(audit["retained_first_Nm"],
                                   [[0.,-.16], [0.,-.168]], atol=1e-12)
        np.testing.assert_allclose(audit["error_first_Nm"], 0., atol=1e-13)
        self.assertAlmostEqual(row["seats"][1]["slip_work_J"], 0., places=12)

    def test_moments_and_departures(self):
        job = crossing()
        job.update(project_shear=True, trace_entry=True, trace_exit=True, trace_normal=True,
                   travel_substeps=None, stages=[{}, {}, {}],
                   travel_m=[{}, {"cap":[.009,0]}, {"cap":[.001,0]}],
                   yaw_rad=[{}, {}, {"cap":.4}])
        job["thermal"]["times_s"] = [0, 1, 2, 3]
        out = layer_contact.solve(**job)
        row = out["summary"][-1]
        seat = row["friction_history"][1]
        self.assertGreater(seat["entered_m2"], 0.)
        self.assertGreater(row["seats"][1]["exit_work_J"], 0.)
        self.assertLess(seat["projection"]["retained_N"][0], -10.)
        np.testing.assert_allclose(seat["projection"]["error_first_Nm"], 0., atol=1e-13)
        np.testing.assert_allclose(seat["projection"]["error_N"], 0., atol=1e-12)
        self.assertAlmostEqual(out["stages"][-1]["result"]["history"][0]["imbalance_J"], 0.)

    def test_hole_round_trip(self):
        job = crossing()
        job.update(stages=[{}, {}, {}],
                   travel_m=[{"cap":[x,0.]} for x in (-.02,.02,-.02)])
        job["thermal"]["times_s"] = [0.,1.,5.,9.]
        job["footprints"]["pad"] = dict(shape=[8,4], holes=[
            [[.125,.25],[.25,.75]], [[.625,.25],[.75,.75]]])
        sites = {"cap":[[.02,.02],[.02,.01]]}
        first, rim = layer_contact.residence(job, sites)["cap"]
        np.testing.assert_allclose(first["intervals_s"],
                                   [[0.,1.5],[2.,3.5],[4.,6.],[6.5,8.],[8.5,9.]])
        self.assertEqual(first["reentries"], 4)
        self.assertAlmostEqual(first["total_s"], 7.)
        self.assertAlmostEqual(first["longest_s"], 2.)
        self.assertAlmostEqual(first["current_s"], .5)
        self.assertEqual(rim["intervals_s"], [[0.,9.]])
        with self.assertRaisesRegex(ValueError, "upper solid"):
            layer_contact.residence(job, {"pad":[[.007,.02]]})

    def test_full_turn_visits(self):
        job = crossing()
        job.update(travel_m=[{},{}], yaw_rad=[{},dict(cap=2*np.pi)], yaw_scans=64)
        job["footprints"]["pad"] = dict(shape=[4,4], holes=[[[.25,.25],[.75,.75]]])
        site = {"cap":[[.032,.02]]}
        row, = layer_contact.residence(job, site)["cap"]
        self.assertEqual(row["reentries"], 4)
        f = np.arccos(5/6)*2/np.pi
        self.assertAlmostEqual(row["total_s"], 1+8*f)
        self.assertAlmostEqual(row["current_s"], f)

    def test_site_clock(self):
        job = crossing()
        job.update(residence_sites_m={"cap":[[.025,.02]]}, trace_entry=True, trace_exit=True)
        out = layer_contact.solve(**job)
        row, = out["residence"]["cap"]
        np.testing.assert_allclose(row["intervals_s"], [[2.375, 3.375]])
        times = [s["time_s"] for s in out["summary"]]
        for t in (2.375, 3.375):
            self.assertIn(t, times)
        for step in out["stages"]:
            self.assertAlmostEqual(step["result"]["history"][0]["imbalance_J"], 0.)

    def test_site_and_pump_clock(self):
        from os_physics import hydraulic
        job = crossing()
        job["footprints"]["base"] = dict(shape=[3,3], holes=[[[1/3,1/3],[2/3,2/3]]])
        job.update(residence_sites_m={"cap":[[.025,.02]]})
        ports = dict(a=dict(pressure_Pa=0., temperature_K=300.),
                     b=dict(pressure_Pa=0., temperature_K=300.))
        branch = dict(a="a", b="b", pump=dict(head_Pa=[100., 0.], curve_Pa_s2_m6=0.),
                      segments=[dict(face=["base", 0, "all"], h_W_m2K=10.,
                                     capacity_J_K=1., initial_K=300.)])
        law = dict(temperature_K=[290., 310.], seed_K=300., resistance_Pa_s_m3=[1e9,1e9])
        out = hydraulic.couple(job, ports, [branch], 2e6, [law], tolerance_K=.01,
                               flow_times_s=[0., 2.8, 5.])
        self.assertEqual(out["times_s"][1:], [r["time_s"] for r in out["layer"]["summary"]])
        for t in (2.375, 2.8, 3.375):
            self.assertIn(t, out["times_s"])
        np.testing.assert_allclose(out["hydraulic"]["flow_m3_s"][0],
                                   [1e-7 if t<=2.8 else 0. for t in out["times_s"][1:]])

    def test_site_dose(self):
        job = crossing()
        job["thermal"]["initial_K"]["cap"] = 301
        job.update(residence_sites_m={"cap":[[.025,.02]]})
        for fixture in job["fixtures"]:
            fixture["fixed_K"] = 301 if fixture["face"][0]=="cap" else 300
        for p in (1e5,0.):
            job["interfaces"][1]["preload_Pa"] = p
            site, = layer_contact.solve(**job)["residence"]["cap"]
            self.assertAlmostEqual(site["total_s"],1.)
            dose = site["dose"]
            self.assertAlmostEqual(dose["pressed_s"],float(p>0))
            self.assertAlmostEqual(dose["pressure_Pa_s"],p)
            self.assertEqual(dose["unmapped_s"],0.)
            self.assertAlmostEqual(dose["heat_down_J_m2"],20+.02*p)
            self.assertAlmostEqual(dose["pressed_heat_down_J_m2"],2020 if p else 0.)

    def test_site_sliding(self):
        job = crossing()
        job.update(residence_sites_m={"cap":[[.025,.02]]},friction_heat_to_faces=[0.,.25])
        for enabled in (True,False):
            if not enabled:
                job.pop("friction_heat_to_faces")
            dose = layer_contact.solve(**job)["residence"]["cap"][0]["dose"]
            # First mapped region relaxes, then 27.5 mm travel at 20 kPa.
            slip = .0275-2e4/1e11
            self.assertAlmostEqual(dose["slip_m"],slip)
            self.assertAlmostEqual(dose["slip_work_J_m2"],2e4*slip)
            self.assertAlmostEqual(dose["upper_friction_J_m2"],.25*2e4*slip*enabled)
            self.assertAlmostEqual(dose["lower_friction_J_m2"],.75*2e4*slip*enabled)
            last = dose["samples"][-1]
            self.assertEqual(last["state"],"slip")
            self.assertAlmostEqual(last["shear_Pa"][0],-2e4)
            self.assertAlmostEqual(last["cumulative_slip_work_J_m2"],dose["slip_work_J_m2"])

    def test_probe_return(self):
        job = crossing()
        job.update(residence_sites_m={"cap":[[.025,.02]]}, stages=[{}, {}, {}],
                   travel_m=[{"cap":[x,0]} for x in (-.08,.08,-.08)])
        job["thermal"]["times_s"] = [0,1,5,9]
        # 3.375 to 6.625 s off the seat. Half the spring survives.
        for rate, fraction in ((None,0.), (np.log(2).item()/3.25,.5), (0.,1.)):
            job["site_memory"] = dict(rate_per_s=rate)
            memory = layer_contact.solve(**job)["residence"]["cap"][0]["memory"]
            a,b = memory["visits"]
            self.assertAlmostEqual(a["slip_work_J_m2"], 2e4*(.04-2e-7))
            self.assertAlmostEqual(b["entry_shear_Pa"][0], -2e4*fraction)
            self.assertAlmostEqual(b["relaxed_J_m2"], .002*(1-fraction**2))
            self.assertAlmostEqual(b["slip_work_J_m2"], 2e4*(.04-(1+fraction)*2e-7))

    def test_probe_rim_exit(self):
        job = crossing()
        job.update(residence_sites_m={"cap":[[0.,.02]]}, site_memory={})
        site = layer_contact.solve(**job)["residence"]["cap"][0]
        self.assertGreater(site["dose"]["unmapped_s"],0.)
        self.assertAlmostEqual(site["memory"]["slip_work_J_m2"],799.996)

    def test_full_reentry(self):
        job = crossing()
        job.update(travel_substeps=None,travel_m=[{"cap":[x,0]} for x in (0,.01,.08,.01,.02)],
                   stages=[{}]*5,wear_m3_J=dict(upper=1e-12,lower=2e-12))
        job["thermal"]["times_s"] = list(range(6))
        for rate, fraction in ((None,0.),(float(np.log(2.)/2),0.5),(0.,1.)):
            out = layer_contact.solve(**job,reentry_rate_per_s=rate)
            returning,last = out["summary"][-2:]
            self.assertAlmostEqual(returning["seats"][1]["force_N"][0],-24*fraction)
            self.assertAlmostEqual(returning["seats"][1]["slip_work_J"],0.)
            if rate is not None:
                self.assertAlmostEqual(returning["friction_history"][1]["reentered_m2"],.0012)
            added = 16*(.01-(1-fraction)*2e-7)
            self.assertAlmostEqual(last["seats"][1]["slip_work_J"],added)
            field = out["stages"][-1]
            self.assertAlmostEqual(sum(field["result"]["history"][0]["friction_nodal_W"]),added)
            for side,coeff in job["wear_m3_J"].items():
                self.assertAlmostEqual(sum(field["material_wear_m3"][side])/coeff,
                                       24*(.01-2e-7)+added)

    def test_rotated_reentry(self):
        job = crossing()
        turn = dict(cap=np.pi/2, base=np.pi/2, pad=np.pi/2)
        job.update(travel_substeps=None, stages=[{}]*4, yaw_rad=[{}, {}, {}, turn],
                   travel_m=[{}, dict(cap=[.01,0]), dict(cap=[.08,0]), dict(cap=[0,.01])])
        job["thermal"]["times_s"] = list(range(5))
        last = layer_contact.solve(**job, reentry_rate_per_s=0.)["summary"][-1]
        self.assertAlmostEqual(last["friction_history"][1]["reentered_m2"], .0012)
        seat = last["seats"][1]
        np.testing.assert_allclose(seat["force_N"], [0., -24., 120.], atol=1e-11)
        self.assertAlmostEqual(seat["slip_work_J"], 0.)
        self.assertAlmostEqual(seat["cumulative_slip_work_J"], 24*(.01-2e-7))

    def test_worn_pressure_and_film(self):
        job = crossing()
        move = dict(moves=[dict(face=["cap", side], translation_m=[1e-5,0,0])
                           for side in ("z+", "z-")])
        job.update(travel_substeps=2, travel_m=[{}, {}], stages=[move, move],
                   residence_sites_m={"cap": [[.01,.02]]}, site_memory={},
                   wear_feedback=True)
        job["thermal"]["times_s"] = list(range(3))
        job["interfaces"][1]["gap_film"] = dict(k_W_mK=.001, depth_m=1e-6)
        for c in (1e-6, 3e-6):
            out = layer_contact.solve(**job, wear_m3_J=dict(upper=c, lower=.5*c))
            slide, hold, _ = out["stages"]
            # Uniform work density over both complete but nonmatching faces.
            work = 2e4*(1e-5-2e-7)
            self.assertAlmostEqual(slide["summary"][0]["seats"][1]["slip_work_J"], .0016*work)
            gap = 1.5*c*work
            opening = gap-5e-7
            pressure = max(0., -2e11*opening)
            h = 20+.02*pressure+.001/(1e-6+max(0., opening))
            row = hold["result"]["history"][0]
            seat = np.asarray(hold["result"]["patch_index"]) == 1
            np.testing.assert_allclose(np.asarray(row["wear_gap_m"])[seat], gap)
            np.testing.assert_allclose(np.asarray(row["pressure_Pa"])[seat], pressure)
            visit = out["residence"]["cap"][0]["memory"]["visits"][0]
            self.assertAlmostEqual(visit["samples"][1]["pressure_Pa"], pressure)
            self.assertAlmostEqual(hold["summary"][0]["conductance_W_K"][1], .0016*h)
            self.assertAlmostEqual(row["imbalance_J"], 0.)

    def test_worn_departure(self):
        job = crossing()
        job.update(travel_substeps=None, travel_m=[{}, dict(cap=[.01,0]), dict(cap=[.08,0])],
                   stages=[{}]*3, wear_feedback=True, wear_m3_J=dict(upper=1e-6, lower=0.),
                   trace_entry=True, trace_exit=True, trace_normal=True)
        job["thermal"]["times_s"] = list(range(4))
        last = layer_contact.solve(**job)["stages"][-1]
        row = last["result"]["history"][0]
        self.assertTrue(row["departure"]["previous_indices"])
        self.assertAlmostEqual(sum(row["departure"]["slip_work_J"]), 0.)
        self.assertAlmostEqual(sum(row["friction_nodal_W"]), 0.)

    def test_worn_state(self):
        job = crossing()
        move = dict(moves=[dict(face=["cap", side],translation_m=[1e-5,0,0])
                           for side in ("z+","z-")])
        job.update(travel_substeps=None,travel_m=[{}],stages=[move],
                   wear_m3_J=dict(upper=1e-4,lower=5e-5))
        job["thermal"]["times_s"] = [0,1]
        stage, = layer_contact.solve(**job)["stages"]
        # Prescribe an independent linear temperature field in the accepted geometry.
        xyz = np.asarray(stage["case"]["structure"]["nodes_m"])
        stage["result"]["history"][0]["temperature_K"] = (300+1000*xyz[:,2]).tolist()
        state = layer_contact.worn_state(stage)
        new = np.asarray(state["nodes_m"])
        np.testing.assert_allclose(state["initial_K"],300+1000*new[:,2],rtol=0,atol=1e-10)
        for layer,sign,c,cv in (("cap",1,1e-4,2e6),("pad",-1,5e-5,1e6)):
            row = state["layers"][layer]
            depth = c*2e4*(1e-5-2e-7)
            loss = .0016*depth*cv
            self.assertAlmostEqual(row["lost_capacity_J_K"],loss,places=12)
            self.assertAlmostEqual(row["removed_J"],loss*(4.5+sign*500*depth),places=10)
            self.assertAlmostEqual(row["projection_error_J"],0.,places=10)
        self.assertEqual(state["layers"]["base"]["removed_m3"],0.)
        for side,row in stage["material_wear_m3"].items():
            stage["material_wear_m3"][side] = (np.asarray(row)*1000).tolist()
        with self.assertRaisesRegex(ValueError,"inverted"):
            layer_contact.worn_state(stage)

    def test_reentry_projection_entry(self):
        job = crossing()
        job.update(travel_substeps=None, stages=[{}]*4,
                   travel_m=[{}, dict(cap=[.01,0]), dict(cap=[.08,0]), dict(cap=[.01,0])],
                   project_shear=True, reentry_rate_per_s=0.,
                   wear_m3_J=dict(upper=1e-12,lower=2e-12))
        job["thermal"]["times_s"] = list(range(5))
        for trace in (False,True):
            out = layer_contact.solve(**job,trace_entry=trace)
            before,last = out["stages"][-2:]
            history = last["summary"][0]["friction_history"][1]
            self.assertAlmostEqual(history["reentered_m2"], .0012)
            self.assertEqual(history["projection"]["retained_m2"], 0.)
            # Reverse over a 30 mm strip. Remove two spring extensions.
            work = 24*(.015-4e-7) if trace else 0.
            seat = last["summary"][0]["seats"][1]
            self.assertAlmostEqual(seat["force_N"][0],24 if trace else -24)
            self.assertAlmostEqual(seat["slip_work_J"],work,places=11)
            self.assertAlmostEqual(sum(last["result"]["history"][0]["friction_nodal_W"]),
                                   work,places=11)
            for side,c in job["wear_m3_J"].items():
                new = sum(last["material_wear_m3"][side])-sum(before["material_wear_m3"][side])
                self.assertAlmostEqual(new/c,work,places=11)

    def test_worn_restart(self):
        job = crossing()
        move = dict(moves=[dict(face=["cap", side],translation_m=[1e-5,0,0])
                           for side in ("z+","z-")])
        job.update(travel_substeps=None,travel_m=[{}],stages=[move],
                   wear_m3_J=dict(upper=1e-6,lower=5e-7), wear_feedback=True)
        job["thermal"]["times_s"] = [0,1]
        stage, = layer_contact.solve(**job)["stages"]
        from os_physics import solve
        case = layer_contact.worn_case(stage,1.,refine=True)
        self.assertGreater(len(case["structure"]["nodes_m"]),len(stage["case"]["structure"]["nodes_m"]))
        row, = solve(case)["history"]
        seat = row["resultants"][1]
        self.assertAlmostEqual(seat["force_N"][2],.0016*41200)
        # Pressure drop releases elastic shear to the new Coulomb cap.
        new = .0016*(.2*41200)*(.2*(1e5-41200)/1e11)
        self.assertAlmostEqual(seat["slip_work_J"],new,places=13)
        self.assertAlmostEqual(seat["cumulative_slip_work_J"],.0016*.196+new,places=13)
        self.assertAlmostEqual(sum(row["friction_nodal_W"]),new,places=13)
        self.assertNotIn("wear_gap_m",row)
        case["contact_state"]["wear_depth_m"] = [0.]*len(case["structure"]["nodes_m"])
        with self.assertRaisesRegex(ValueError,"wear_depth_m"):
            solve(case)

    def test_worn_hold_no_replay(self):
        from os_physics import solve
        job = crossing()
        job.update(travel_substeps=None,travel_m=[{},dict(cap=[.01,0])],
                   wear_m3_J=dict(upper=0.,lower=0.))
        stage = layer_contact.solve(**job)["stages"][-1]
        case = layer_contact.worn_case(stage,2.)
        row, = solve(case)["history"]
        self.assertAlmostEqual(row["resultants"][1]["cumulative_slip_work_J"],24*(.01-2e-7))
        self.assertAlmostEqual(sum(row["friction_nodal_W"]),0.,places=13)
        self.assertAlmostEqual(row["stored_J"],0.,places=10)
