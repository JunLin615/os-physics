import unittest

from os_physics import examples, layer_contact


class LayerContact(unittest.TestCase):
    def test_cycle(self):
        result = examples.solve("analysis/layer_contact")
        initial, sliding, lifted, seated = result["summary"]
        self.assertGreater(sliding["seats"][1]["slip_work_J"], 0)
        self.assertEqual(lifted["seats"][1]["closed_m2"], 0)
        self.assertAlmostEqual(lifted["conductance_W_K"][1], 20*.0012)
        self.assertAlmostEqual(seated["seats"][1]["closed_m2"], .0012)
        self.assertGreater(seated["conductance_W_K"][1], lifted["conductance_W_K"][1])
        for row in result["result"]["history"]:
            self.assertAlmostEqual(row["imbalance_J"], 0., places=7)
            self.assertAlmostEqual(sum(row["slip_work_J"]), sum(row["friction_nodal_W"]), places=9)

    def test_series(self):
        case = examples.load("analysis/layer_contact")
        case["stages"] = case["stages"][:1]
        case.pop("friction_heat_to_faces")
        for k in ("initial_K", "times_s", "capacity_J_m3K"):
            case["thermal"].pop(k)
        for material in case["materials"].values():
            material.update(alpha_per_K=0., nu=0.)
        for seat in case["interfaces"]:
            seat.update(slope_W_KN=0., background_W_m2K=2000.)
        row = layer_contact.solve(**case)["summary"][0]
        # Three solids and two area resistances in series.
        resistance = (.004/150+.0005+.002/25+2/2000)/.0012
        self.assertAlmostEqual(row["layers"]["cap"]["peak_K"], 300+4*resistance)
        for flow in row["heat_down_W"]:
            self.assertAlmostEqual(flow, 4.)

    def test_offset_pad(self):
        job = examples.load("analysis/layer_contact")
        job["footprints"] = {"pad": dict(origin_m=[.013, .004], size_m=[.03, .032],
                                         shape=[3, 3], holes=[])}
        for seat in job["interfaces"]:
            seat.update(overlap_m2=.027*.032-.017*.02,
                        gap_film=dict(k_W_mK=.024, depth_m=20e-6))
        out = layer_contact.solve(**job)
        for i, (a, b) in enumerate(((436, 676), (676, 436))):
            info = out["result"]["overlap"][str(i)]
            self.assertAlmostEqual(info["area_m2"], 524e-6)
            self.assertAlmostEqual(info["uncovered_a_m2"], a*1e-6)
            self.assertAlmostEqual(info["uncovered_b_m2"], b*1e-6)
        for step in out["result"]["history"]:
            self.assertAlmostEqual(step["imbalance_J"], 0., places=7)
            for seat in step["resultants"]:
                for err in seat["transfer"]["balance_Nm"]:
                    self.assertAlmostEqual(err, 0.)
        _, sliding, lifted, seated = out["summary"]
        self.assertGreater(sliding["seats"][1]["slip_work_J"], 0.)
        self.assertEqual(lifted["seats"][1]["closed_m2"], 0.)
        self.assertGreater(seated["seats"][1]["closed_m2"], 0.)
        self.assertLess(lifted["conductance_W_K"][1], 524e-6*(20+1200))
        job["interfaces"][0]["overlap_m2"] = .03*.032
        with self.assertRaisesRegex(ValueError, "overlap_m2"):
            layer_contact.solve(**job)

    def test_open_film_series(self):
        case = examples.load("analysis/layer_contact")
        case.update(shape=[2, 2], holes=[], stages=case["stages"][2:3])
        case.pop("friction_heat_to_faces")
        for k in ("initial_K", "times_s", "capacity_J_m3K"):
            case["thermal"].pop(k)
        for material in case["materials"].values():
            material.update(alpha_per_K=0.)
        for seat in case["interfaces"]:
            seat.update(background_W_m2K=0., gap_m=5e-6,
                        gap_film=dict(k_W_mK=.024, depth_m=20e-6))
        row = layer_contact.solve(**case)["summary"][0]
        # Top moves another 8 micrometres. Both seats carry only heat.
        resistance = (.004/150+.0005+.002/25+58e-6/.024)/.0016
        self.assertAlmostEqual(row["layers"]["cap"]["peak_K"], 300+4*resistance)
        for i, thickness in enumerate((25e-6, 33e-6)):
            self.assertEqual(row["seats"][i]["closed_m2"], 0.)
            self.assertAlmostEqual(row["conductance_W_K"][i], .0016*.024/thickness)
            self.assertAlmostEqual(row["heat_down_W"][i], 4.)
        case["interfaces"][0]["gap_film"]["depth_m"] = 0.
        with self.assertRaisesRegex(ValueError, "gap_film"):
            layer_contact.solve(**case)

    def test_coolant_cycle(self):
        job = examples.load("analysis/layer_contact")
        stream = dict(capacity_rate_W_K=.2, inlet_K=295., segments=[
            dict(face=[name, 0, "all"], h_W_m2K=1000.) for name in ("cap", "pad", "base")])
        job["thermal"]["coolant_streams"] = [stream]
        out = layer_contact.solve(**job)
        for step in out["result"]["history"]:
            report, = step["coolant_streams"]
            self.assertAlmostEqual(report["heat_out_W"], .2*(report["outlet_K"]-295.))
            self.assertAlmostEqual(step["rejected_J"], sum(step["sink_W"])+report["heat_out_W"])
            self.assertAlmostEqual(step["imbalance_J"], 0.)
            for seg, thickness in zip(report["segments"], [.002, .0005, .004]):
                self.assertAlmostEqual(seg["area_m2"], .08*thickness)
                self.assertAlmostEqual(seg["heat_out_W"],
                                       80*thickness*(seg["wall_K"]-seg["outlet_K"]))
        self.assertLess(out["summary"][-1]["layers"]["cap"]["peak_K"],
                        examples.solve("analysis/layer_contact")["summary"][-1]["layers"]["cap"]["peak_K"])
        stream["segments"].append(dict(face=["base", 0, "x-"], h_W_m2K=100.))
        with self.assertRaisesRegex(ValueError, "used once"):
            layer_contact.solve(**job)

    def test_isothermal_walls(self):
        job = examples.load("analysis/layer_contact")
        job["stages"] = job["stages"][:1]
        job.pop("friction_heat_to_faces")
        for k in ("initial_K", "times_s", "capacity_J_m3K"):
            job["thermal"].pop(k)
        # UA = C on each segment, each outlet bisects inlet and wall.
        job["thermal"]["coolant_streams"] = [dict(capacity_rate_W_K=.04, inlet_K=290.,
            segments=[dict(face=["cap", 0, "x+"], h_W_m2K=1000.),
                      dict(face=["base", 0, "y-"], h_W_m2K=500.)])]
        job["fixtures"].extend([dict(face=["cap", 0, "x+"], fixed_K=320.),
                                dict(face=["base", 0, "y-"], fixed_K=300.)])
        for material in job["materials"].values():
            material.update(alpha_per_K=0.)
        step = layer_contact.solve(**job)["result"]["history"][0]
        report, = step["coolant_streams"]
        self.assertAlmostEqual(report["segments"][0]["outlet_K"], 305.)
        self.assertAlmostEqual(report["segments"][1]["heat_out_W"], -.1)
        self.assertAlmostEqual(report["outlet_K"], 302.5)
        self.assertAlmostEqual(sum(step["sink_W"]), 3.5)
        self.assertAlmostEqual(step["balance_W"], 0.)

    def test_perforated_travel(self):
        job = examples.load("analysis/layer_contact")
        job.pop("friction_heat_to_faces")
        for seat in job["interfaces"]:
            seat.update(mu=0., slope_W_KN=0., background_W_m2K=1000.)
        for stage in job["stages"]:
            stage["moves"][0]["translation_m"][0] = 0.
        job["travel_m"] = [{"cap": [x, 0.]} for x in (0., .005, .01, 0.)]
        out = layer_contact.solve(**job)
        previous = None
        for i, (step, area) in enumerate(zip(out["stages"], [1200, 900, 600, 1200])):
            # Width decreases by x and the union of both holes grows by 20 mm * x.
            row = step["summary"][0]
            self.assertEqual(row["time_s"], i+1)
            self.assertAlmostEqual(row["overlap_m2"][1], area*1e-6)
            self.assertAlmostEqual(row["conductance_W_K"][1], area*.001)
            self.assertAlmostEqual(row["conductance_W_K"][0], 1.2)
            if previous is not None:
                self.assertEqual(step["case"]["thermal"]["initial_K"], previous)
            end = step["result"]["history"][0]
            self.assertAlmostEqual(end["imbalance_J"], 0.)
            previous = end["temperature_K"]
        job["travel_m"][0]["cap"] = [.041, 0.]
        with self.assertRaisesRegex(ValueError, "positive overlap"):
            layer_contact.solve(**job)
        job["interfaces"][0]["mu"] = .1
        with self.assertRaisesRegex(ValueError, "frictionless"):
            layer_contact.solve(**job)

    def test_full_detachment_and_return(self):
        job = examples.load("analysis/layer_contact")
        job.pop("friction_heat_to_faces")
        for seat in job["interfaces"]:
            seat["mu"] = 0.
        job.update(holes=[], shape=[2,2], allow_detach=True,
                   travel_m=[{}, {"cap":[.05,0]}, {"pad":[.05,0]}, {}])
        out = layer_contact.solve(**job)
        rows = out["summary"]
        self.assertEqual(rows[1]["overlap_m2"], [.0016, 0.])
        self.assertEqual(rows[2]["heat_down_W"], [0., 0.])
        self.assertEqual(rows[2]["conductance_W_K"], [0., 0.])
        self.assertEqual(rows[2]["seats"][1]["force_N"], [0.,0.,0.])
        self.assertIsNone(rows[2]["seats"][0]["mean_relative_m"])
        self.assertGreater(rows[3]["seats"][1]["closed_m2"], 0.)
        for step in out["stages"]:
            self.assertAlmostEqual(step["result"]["history"][0]["imbalance_J"], 0.)

    def test_nonmatching_uniform_slide(self):
        job = examples.load("analysis/layer_contact")
        job.update(holes=[], shape=[2,2], carry_friction=True, allow_detach=True,
                   footprints={"cap": dict(shape=[3,2])},
                   travel_m=[{}, {"cap":[.001,0]}, {"pad":[.05,0]}, {}])
        for stage in job["stages"]:
            stage.pop("moves")
        for layer in ("cap", "pad", "base"):
            for side in ("z-", "z+"):
                if not any(f["face"] == [layer, side] for f in job["fixtures"]):
                    job["fixtures"].append(dict(face=[layer, side], fixed_axes=[0,1,2]))
        job["fixtures"][2] = dict(face=["pad","z-"], fixed_axes=[0,1,2])
        job["interfaces"][1].update(preload_Pa=1e5)
        for mat in job["materials"].values():
            mat.update(alpha_per_K=0.)
        result = layer_contact.solve(**job)
        # Coulomb traction 20 kPa. Subtract reversible extension tau/kt.
        area = .039*.04
        work = area*2e4*(.001-2e4/1e11)
        slide = result["summary"][1]["seats"][1]
        self.assertAlmostEqual(slide["force_N"][0], -2e4*area)
        self.assertAlmostEqual(slide["slip_work_J"], work)
        for r in result["summary"][1:]:
            self.assertAlmostEqual(r["seats"][1]["cumulative_slip_work_J"], work)
            for m in r["seats"][1]["transfer"]["balance_Nm"]:
                self.assertAlmostEqual(m, 0.)
        for i, stage in enumerate(result["stages"]):
            row = stage["result"]["history"][0]
            self.assertAlmostEqual(sum(row["friction_nodal_W"]), work if i == 1 else 0.)
            self.assertAlmostEqual(row["imbalance_J"], 0.)
        self.assertEqual(result["summary"][-1]["friction_history"][1]["carried_m2"], 0.)

    def test_chart_seed(self):
        from os_physics import contact_chart
        chart = contact_chart.solve(**dict(examples.load("analysis/chart_pair"), snapshot_step=-1))
        energy = chart["solid"]["history"][-1]["resultants"][0]["cumulative_slip_work_J"]
        job = examples.load("analysis/layer_contact")
        job.update(holes=[], size_m=[.01,.01], shape=[2,2], carry_friction=True,
                   travel_m=[{}]*4, initial_charts=[None,dict(snapshot=chart["snapshot"],pair="seat")])
        first = layer_contact.solve(**job)["stages"][0]
        report = first["summary"][0]["friction_history"][1]
        self.assertAlmostEqual(report["prior_J"], energy, places=14)
        self.assertAlmostEqual(report["carried_m2"], .0001)
        row = first["result"]["history"][0]
        self.assertAlmostEqual(sum(row["friction_nodal_W"]), sum(row["slip_work_J"]))
        self.assertTrue(any(any(a) for a in first["case"]["contact_state"]["anchor_m"]))

    def test_rotated_chart_seed(self):
        from os_physics import contact_chart
        import numpy as np
        chart = contact_chart.solve(**dict(examples.load("analysis/chart_pair"), snapshot_step=-1))
        job = examples.load("analysis/layer_contact")
        job.update(holes=[], size_m=[.01,.01], shape=[2,2], carry_friction=True,
                   travel_m=[{}], initial_charts=[None,dict(snapshot=chart["snapshot"],pair="seat")])
        job["stages"] = job["stages"][:1]
        job["thermal"]["times_s"] = [0, 1]
        first = layer_contact.solve(**job)["stages"][0]
        job.update(yaw_rad=[dict(base=.7,pad=.7,cap=.7)])
        turned = layer_contact.solve(**job)["stages"][0]
        def resultant(step):
            state = step["case"]["contact_state"]
            return np.array(step["result"]["weight_m2"]) @ np.array(state["anchor_m"])[:, :2]
        self.assertAlmostEqual(turned["summary"][0]["friction_history"][1]["carried_m2"], .0001)
        np.testing.assert_allclose(resultant(turned), resultant(first) @ layer_contact._spin(.7),
                                   atol=1e-18)
