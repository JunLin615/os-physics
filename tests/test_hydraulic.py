import json
import unittest

from os_physics import examples, hydraulic, layer_contact


class Hydraulic(unittest.TestCase):
    def setUp(self):
        self.ports = dict(left=dict(pressure_Pa=[300., 0., 100., 300.], temperature_K=295.),
                          right=dict(pressure_Pa=[0., 300., 100., 0.], temperature_K=298.))
        self.branches = [dict(a=a, b=b, resistance_Pa_s_m3=r*1e9,
                              segments=[dict(face=[name, 0, "all"], h_W_m2K=800.,
                                             capacity_J_K=.4, initial_K=295.)])
                         for a, b, r, name in (("mid", "right", 1., "base"),
                                               ("left", "mid", 3., "pad"),
                                               ("left", "mid", 1.5, "cap"))]

    def test_mix_split_stop(self):
        net = hydraulic.solve(self.ports, self.branches, 2e6, intervals=4)
        for value, target in zip(net["pressure_Pa"]["mid"], [150., 150., 100., 150.]):
            self.assertAlmostEqual(value, target, places=11)
        for flows, q in zip(net["flow_m3_s"], [1.5e-7, .5e-7, 1e-7]):
            for value, target in zip(flows, [q, -q, 0., q]):
                self.assertAlmostEqual(value, target, places=18)
        job = examples.load("analysis/layer_contact")
        job["thermal"]["coolant_streams"] = json.loads(json.dumps(net["coolant_streams"]))
        rows = layer_contact.solve(**job)["result"]["history"]
        for i, row in enumerate(rows):
            self.assertAlmostEqual(row["imbalance_J"], 0.)
            a, b, c = row["coolant_streams"]
            mixed = (b["outlet_K"]+2*c["outlet_K"])/3
            if i == 1:
                self.assertAlmostEqual(b["inlet_K"], a["outlet_K"])
                self.assertAlmostEqual(c["inlet_K"], a["outlet_K"])
                power = .3*(mixed-298.)
            elif i == 2:
                power = 0.
            else:
                self.assertAlmostEqual(a["inlet_K"], mixed)
                power = .3*(a["outlet_K"]-295.)
            self.assertAlmostEqual(sum(s["heat_out_W"] for s in (a, b, c)), power)

    def test_steady(self):
        self.ports["left"]["pressure_Pa"] = 300.
        self.ports["right"]["pressure_Pa"] = 0.
        net = hydraulic.solve(self.ports, self.branches, 2e6)
        self.assertAlmostEqual(net["net_supply_m3_s"]["left"], 1.5e-7, places=18)
        self.assertAlmostEqual(net["net_supply_m3_s"]["right"], -1.5e-7, places=18)

    def test_invalid(self):
        self.branches[0].update(a="x", b="y")
        with self.assertRaisesRegex(ValueError, "pressure port"):
            hydraulic.solve(self.ports, self.branches, 2e6, intervals=4)
        self.branches[0]["resistance_Pa_s_m3"] = -1.
        with self.assertRaisesRegex(ValueError, "resistance"):
            hydraulic.solve(self.ports, self.branches, 2e6, intervals=4)

    def test_pumped_parallel_loop(self):
        self.branches[0].update(b="left", pump=dict(
            head_Pa=[300., 800., 0., 300.], curve_Pa_s2_m6=1e16))
        net = hydraulic.solve({"left": dict(pressure_Pa=500.)}, self.branches, 2e6, intervals=4)
        self.assertEqual(net["net_supply_m3_s"], {})
        job = examples.load("analysis/layer_contact")
        job["thermal"]["coolant_streams"] = json.loads(json.dumps(net["coolant_streams"]))
        rows = layer_contact.solve(**job)["result"]["history"]
        for i, q in enumerate([1e-7, 2e-7, 0., 1e-7]):
            self.assertAlmostEqual(net["pressure_Pa"]["mid"][i], 500.-1e9*q)
            for flow, factor in zip(net["flow_m3_s"], [1., 1/3, 2/3]):
                self.assertAlmostEqual(flow[i], factor*q, places=18)
            self.assertAlmostEqual(net["pump_power_W"][0][i], 2e9*q*q, places=15)
            a, b, c = rows[i]["coolant_streams"]
            if q:
                self.assertAlmostEqual(a["inlet_K"], (b["outlet_K"]+2*c["outlet_K"])/3)
                for branch in (b, c):
                    self.assertAlmostEqual(branch["inlet_K"], a["outlet_K"])
            self.assertAlmostEqual(sum(s["heat_out_W"] for s in (a, b, c)), 0.)
            self.assertAlmostEqual(rows[i]["imbalance_J"], 0.)

    def test_pump_backflow(self):
        branch = dict(self.branches[0], a="left", pump=dict(head_Pa=100., curve_Pa_s2_m6=1e16))
        net = hydraulic.solve(self.ports, [branch], 2e6, intervals=4)
        self.assertAlmostEqual(net["flow_m3_s"][0][1], -1e-7, places=18)
        self.assertAlmostEqual(net["pump_power_W"][0][1], -2e-5, places=15)
        self.assertEqual(net["coolant_streams"][0]["inlet_K"][1], 298.)
        self.ports["left"].pop("temperature_K")
        with self.assertRaisesRegex(ValueError, "single gauge"):
            hydraulic.solve(self.ports, [branch], 2e6, intervals=4)

    def test_loop_with_axial_conduction(self):
        a, b, c = self.branches
        a.update(b="left", pump=dict(head_Pa=[200., 0., 200., 200.], curve_Pa_s2_m6=0.),
                 axial_W_K=[.2])
        a["segments"].append(dict(c["segments"][0], initial_K=315.))
        net = hydraulic.solve({"left": dict(pressure_Pa=0.)}, [a, b], 2e6, intervals=4)
        job = examples.load("analysis/layer_contact")
        job["thermal"]["coolant_streams"] = net["coolant_streams"]
        rows = layer_contact.solve(**job)["result"]["history"]
        for i, row in enumerate(rows):
            trunk, back = row["coolant_streams"]
            if i != 1:
                self.assertAlmostEqual(trunk["inlet_K"], back["outlet_K"])
                self.assertAlmostEqual(back["inlet_K"], trunk["outlet_K"])
            first, second = trunk["segments"]
            self.assertAlmostEqual(first["axial_out_W"], .2*(first["outlet_K"]-second["outlet_K"]))
            self.assertAlmostEqual(first["axial_out_W"], -second["axial_out_W"])
            self.assertAlmostEqual(first["wall_out_W"], first["heat_out_W"]+first["storage_W"]
                                   +first["axial_out_W"])
            self.assertAlmostEqual(row["imbalance_J"], 0.)
        self.assertLess(rows[1]["coolant_streams"][0]["segments"][0]["axial_out_W"], 0.)

    def test_exchange_reverses_and_stops(self):
        a, b, c = self.branches
        a.update(axial_W_K=[.2], exchange=[dict(segment=1, to=[1, 0], W_K=.4)])
        a["segments"].append(dict(c["segments"][0], initial_K=315.))
        net = hydraulic.solve(self.ports, [a, b], 2e6, intervals=4)
        job = examples.load("analysis/layer_contact")
        job["thermal"]["coolant_streams"] = net["coolant_streams"]
        for row in layer_contact.solve(**job)["result"]["history"]:
            trunk, pad = row["coolant_streams"]
            x, y = trunk["segments"]
            z, = pad["segments"]
            self.assertAlmostEqual(x["exchange_out_W"], 0.)
            self.assertAlmostEqual(y["exchange_out_W"], .4*(y["outlet_K"]-z["outlet_K"]))
            self.assertAlmostEqual(y["exchange_out_W"], -z["exchange_out_W"])
            for cell in (x, y, z):
                self.assertAlmostEqual(cell["wall_out_W"], cell["heat_out_W"]+cell["storage_W"]
                                       +cell.get("axial_out_W", 0.)+cell["exchange_out_W"])
            self.assertAlmostEqual(row["imbalance_J"], 0.)
        net["coolant_streams"][1]["exchange"] = [dict(segment=0, to=[0, 1], W_K=.4)]
        with self.assertRaisesRegex(ValueError, "only once"):
            layer_contact.solve(**job)

    def test_exchange_loop(self):
        a, b, c = self.branches
        a.update(b="left", pump=dict(head_Pa=200., curve_Pa_s2_m6=0.))
        b.update(exchange=[dict(segment=0, to=[2, 0], W_K=.3)])
        net = hydraulic.solve({"left": dict(pressure_Pa=0.)}, self.branches, 2e6, intervals=4)
        job = examples.load("analysis/layer_contact")
        job["thermal"]["coolant_streams"] = net["coolant_streams"]
        for row in layer_contact.solve(**job)["result"]["history"]:
            trunk, pad, cap = row["coolant_streams"]
            self.assertAlmostEqual(trunk["inlet_K"], (pad["outlet_K"]+2*cap["outlet_K"])/3)
            self.assertAlmostEqual(pad["inlet_K"], trunk["outlet_K"])
            self.assertAlmostEqual(cap["inlet_K"], trunk["outlet_K"])
            self.assertAlmostEqual(row["imbalance_J"], 0.)

    def test_inertial_loop_coasts_and_restarts(self):
        a, b, c = self.branches
        a.update(b="left", pump=dict(head_Pa=[400., 0., 0., 0.], curve_Pa_s2_m6=0.),
                 inertance_Pa_s2_m3=2e9)
        gauge = {"left": dict(pressure_Pa=500.)}
        steps = [1., 1., 2., .5]
        net = hydraulic.solve(gauge, self.branches, 2e6, intervals=4, dt_s=steps)
        old = 0.
        for j, q in enumerate([1e-7, 5e-8, 5e-8/3, 5e-8/4.5]):
            for flow, fraction in zip(net["flow_m3_s"], [1., 1/3, 2/3]):
                self.assertAlmostEqual(flow[j], q*fraction, places=18)
            self.assertAlmostEqual(net["inertial_drop_Pa"][0][j], 2e9*(q-old)/steps[j])
            self.assertAlmostEqual(net["kinetic_energy_J"][0][j], 1e9*q*q, places=18)
            self.assertAlmostEqual(net["pump_power_W"][0][j]*steps[j],
                                   2e9*q*q*steps[j]+1e9*(q*q-old*old+(q-old)**2), places=18)
            old = q
        job = examples.load("analysis/layer_contact")
        job["thermal"].update(times_s=[0., 1., 2., 4., 4.5], coolant_streams=net["coolant_streams"])
        for row in layer_contact.solve(**job)["result"]["history"]:
            self.assertAlmostEqual(row["imbalance_J"], 0.)
        a["pump"]["head_Pa"] = 0.
        init = [f[1] for f in net["flow_m3_s"]]
        restart = hydraulic.solve(gauge, self.branches, 2e6, intervals=2, dt_s=steps[2:],
                                  initial_flow_m3_s=init)
        self.assertEqual(restart["flow_m3_s"], [f[2:] for f in net["flow_m3_s"]])
        with self.assertRaisesRegex(ValueError, "balance"):
            hydraulic.solve(gauge, self.branches, 2e6, intervals=2, dt_s=1.,
                            initial_flow_m3_s=[1., 0., 0.])

    def test_inertial_pump_backflow(self):
        branch = dict(self.branches[0], a="left", pump=dict(head_Pa=100., curve_Pa_s2_m6=1e16),
                      inertance_Pa_s2_m3=1e9)
        with self.assertRaisesRegex(ValueError, "dt_s"):
            hydraulic.solve(self.ports, [branch], 2e6, intervals=4)
        net = hydraulic.solve(self.ports, [branch], 2e6, intervals=4, dt_s=1.)
        old = 0.
        for j, q in enumerate(net["flow_m3_s"][0]):
            self.assertAlmostEqual(1e9*(q-old)+1e9*q+1e16*q*abs(q),
                                   [400., -200., 100., 400.][j])
            old = q
        self.assertLess(net["flow_m3_s"][0][1], 0.)

    def test_drive_and_branch_heat(self):
        # Q = +/- 1 m3/s. Bidirectional conversion at 80%, plus fixed loss.
        ports = dict(a=dict(pressure_Pa=[0., -20., -10.], temperature_K=300.),
                     b=dict(pressure_Pa=0., temperature_K=300.))
        branch = dict(self.branches[0], a="a", b="b", resistance_Pa_s_m3=6.,
                      pump=dict(head_Pa=10., curve_Pa_s2_m6=4.,
                                drive_efficiency=.8, idle_loss_W=.5))
        net = hydraulic.solve(ports, [branch], 2e6, intervals=3)
        for key, values in dict(flow_m3_s=[1., -1., 0.], pressure_power_W=[0., 20., 0.],
                                resistance_heat_W=[6., 6., 0.], pump_drag_W=[4., 4., 0.],
                                pump_power_W=[6., -14., 0.], drive_input_W=[13., -7.5, .5],
                                pump_heat_W=[7., 6.5, .5], drive_loss_W=[3., 2.5, .5]).items():
            for actual, expected in zip(net[key][0], values):
                self.assertAlmostEqual(actual, expected, msg=key)
        branch["pump"]["drive_efficiency"] = 1.1
        with self.assertRaisesRegex(ValueError, "drive_efficiency"):
            hydraulic.solve(ports, [branch], 2e6, intervals=3)

    def test_energy_partition_inertial_restart(self):
        branch = dict(self.branches[0], a="left", inertance_Pa_s2_m3=1e9,
                      pump=dict(head_Pa=100., curve_Pa_s2_m6=1e16, drive_efficiency=.7))
        steps = [.5, 1., .25, 2.]
        old = -2e-7
        net = hydraulic.solve(self.ports, [branch], 2e6, intervals=4, dt_s=steps,
                              initial_flow_m3_s=[old])
        for j, dt in enumerate(steps):
            q = net["flow_m3_s"][0][j]
            self.assertAlmostEqual(net["time_discretization_loss_J"][0][j], 5e8*(q-old)**2, places=18)
            self.assertAlmostEqual(net["kinetic_change_J"][0][j], 5e8*(q*q-old*old), places=18)
            power = net["pressure_power_W"][0][j]+net["drive_input_W"][0][j]
            heat = net["resistance_heat_W"][0][j]+net["pump_heat_W"][0][j]
            self.assertAlmostEqual(dt*(power-heat), net["kinetic_change_J"][0][j]
                                   +net["time_discretization_loss_J"][0][j], places=18)
            old = q

    def test_heat_routes_with_and_without_exchange(self):
        a, b, c = self.branches
        a.update(b="left", pump=dict(head_Pa=[400., 0., 0., 0.], curve_Pa_s2_m6=1e16,
                                    drive_efficiency=.8, idle_loss_W=.3),
                 heat_to_segments=dict(pump=[.5, .25], resistance=[0., 1.]),
                 axial_W_K=[.2], inertance_Pa_s2_m3=2e9)
        a["segments"].append(c["segments"][0])
        b.update(heat_to_segments=dict(resistance=[1.]))
        for exchange in ([], [dict(segment=1, to=[1, 0], W_K=.4)]):
            a["exchange"] = exchange
            net = hydraulic.solve(dict(left=dict(pressure_Pa=0.)), [a, b], 2e6, intervals=4, dt_s=1.)
            job = examples.load("analysis/layer_contact")
            job["thermal"]["coolant_streams"] = json.loads(json.dumps(net["coolant_streams"]))
            for i, row in enumerate(layer_contact.solve(**job)["result"]["history"]):
                self.assertAlmostEqual(row["imbalance_J"], 0.)
                trunk, back = row["coolant_streams"]
                self.assertAlmostEqual(trunk["heat_out_W"]+back["heat_out_W"], 0.)
                pump = net["pump_heat_W"][0][i]
                expected = [.5*pump, .25*pump+net["resistance_heat_W"][0][i],
                            net["resistance_heat_W"][1][i]]
                for cell, watts in zip(trunk["segments"]+back["segments"], expected):
                    self.assertAlmostEqual(cell["source_W"], watts, places=14)
                    self.assertAlmostEqual(cell["wall_out_W"]+watts,
                                           cell["storage_W"]+cell["heat_out_W"]
                                           +cell.get("axial_out_W", 0.)+cell.get("exchange_out_W", 0.))
        self.assertNotIn("source_W", a["segments"][0])
        a["heat_to_segments"]["pump"] = [.6, .5]
        with self.assertRaisesRegex(ValueError, "fractions"):
            hydraulic.solve(dict(left=dict(pressure_Pa=0.)), [a, b], 2e6, intervals=4, dt_s=1.)

    def test_feedback(self):
        a = dict(self.branches[0], a="left", pump=dict(head_Pa=100.,curve_Pa_s2_m6=0.),
                 heat_to_segments=dict(pump=[1.], resistance=[1.]))
        a.pop("resistance_Pa_s_m3")
        law = dict(temperature_K=[290.,310.], seed_K=300., resistance_Pa_s_m3=[2e9,1e9],
                   drive_efficiency=[.5,.9])
        job = examples.load("analysis/layer_contact")
        job["stages"] = job["stages"][:2]
        job["thermal"]["times_s"] = [0,1,2]
        for port in self.ports.values():
            port["pressure_Pa"] = port["pressure_Pa"][:2]
        def run(**kw):
            return hydraulic.couple(job,self.ports,[a],2e6,[law],tolerance_K=1e-7,**kw)
        r = run()
        self.assertGreater(len(r["residuals_K"]),1)
        for i,row in enumerate(r["layer"]["result"]["history"]):
            t = row["coolant_streams"][0]["outlet_K"]
            pressure = self.ports["left"]["pressure_Pa"][i]-self.ports["right"]["pressure_Pa"][i]+100
            q = pressure/(2e9-5e7*(t-290))
            self.assertAlmostEqual(q,r["hydraulic"]["flow_m3_s"][0][i],14)
            eff = .5+.02*(t-290)
            power = 100*q*(1/eff if q>0 else eff)
            self.assertAlmostEqual(power,r["hydraulic"]["drive_input_W"][0][i],11)
            self.assertAlmostEqual(row["imbalance_J"],0.)
        with self.assertRaisesRegex(ValueError,"unresolved"):
            run(max_iterations=1)

    def test_moving_series(self):
        a, b, c = self.branches
        a.update(a="left", pump=dict(head_Pa=[100., 100., 0., 100.], curve_Pa_s2_m6=0.))
        a.pop("resistance_Pa_s_m3")
        a["segments"].append(dict(c["segments"][0], initial_K=310.))
        law = dict(temperature_K=[290., 320.], seed_K=300.,
                   segment_resistance_Pa_s_m3=[[2e9, 1.4e9], [1e9, 1.3e9]],
                   drive_efficiency=[.5, .8], pump_segment=0)
        job = examples.load("analysis/layer_contact")
        job.update(carry_friction=True, travel_substeps=2,
                   travel_m=[{"cap": [x, 0.]} for x in (0., .001, .002, .001)])
        out = hydraulic.couple(job, self.ports, [a], 2e6, [law], tolerance_K=1e-8)
        rows = out["layer"]["summary"]
        self.assertGreater(len(rows), 4)
        ends = [r for r in rows if r["stage_fraction"] == 1.]
        for j, row in enumerate(ends):
            stream = row["coolant_streams"][0]
            x, y = [cell["outlet_K"]-290 for cell in stream["segments"]]
            q = [400., -200., 0., 400.][j]/(3e9-2e7*x+1e7*y)
            self.assertAlmostEqual(q, out["hydraulic"]["flow_m3_s"][0][j], 15)
            self.assertAlmostEqual(.5+.01*x, out["branches"][0]["pump"]["drive_efficiency"][j])
            self.assertAlmostEqual(out["outlet_K"][0][j], 290+(x if q < 0 else y))
        for step in out["layer"]["stages"]:
            self.assertAlmostEqual(step["result"]["history"][0]["imbalance_J"], 0.)

    def test_pump_clock(self):
        ports = dict(left=dict(pressure_Pa=-100., temperature_K=295.),
                     right=dict(pressure_Pa=0., temperature_K=299.))
        a = dict(self.branches[0], a="left", pump=dict(
            head_Pa=[300., 0., 300.], curve_Pa_s2_m6=0., idle_loss_W=[.1, .2, .3]),
            inertance_Pa_s2_m3=1e8, heat_to_segments=dict(pump=[1.], resistance=[1.]))
        a.pop("resistance_Pa_s_m3")
        law = dict(temperature_K=[290., 320.], seed_K=300., resistance_Pa_s_m3=[2e9, 1.4e9])
        job = examples.load("analysis/layer_contact")
        job["stages"] = job["stages"][:2]
        job["thermal"]["times_s"] = [0., 1., 2.]
        for moving in [False, True]:
            if moving:
                job.update(carry_friction=True, travel_substeps=2, travel_m=[{}, {"cap":[.001, 0.]}])
            out = hydraulic.couple(job, ports, [a], 2e6, [law], tolerance_K=1e-8,
                                   flow_times_s=[0., .5, 1.25, 2.])
            self.assertEqual(out["times_s"], [0., .5, 1., 1.25]+([1.5] if moving else [])+[2.])
            net = out["hydraulic"]
            wall = out["layer"]
            rows = ([step["result"]["history"][0] for step in wall["stages"]] if moving
                    else wall["result"]["history"])
            old, temperature = 0., 295.
            for i, row in enumerate(rows):
                dt = out["times_s"][i+1]-out["times_s"][i]
                j = out["command_index"][i]
                cell = row["coolant_streams"][0]["segments"][0]
                t = cell["outlet_K"]
                r = 2e9-2e7*(t-290.)
                q = ([200., -100., 200.][j]+old*1e8/dt)/(r+1e8/dt)
                self.assertAlmostEqual(q, net["flow_m3_s"][0][i], 15)
                self.assertAlmostEqual(cell["source_W"], [.1,.2,.3][j]+r*q*q)
                self.assertAlmostEqual(cell["storage_W"], .4*(t-temperature)/dt)
                self.assertAlmostEqual(row["imbalance_J"], 0.)
                old, temperature = q, t
            self.assertLess(net["flow_m3_s"][0][1], 0.)
        self.assertEqual(wall["summary"][2]["travel_m"]["cap"], [.00025, 0.])
        self.assertEqual(a["pump"]["head_Pa"], [300., 0., 300.])
        with self.assertRaisesRegex(ValueError, "flow_times_s"):
            hydraulic.couple(job, ports, [a], 2e6, [law], tolerance_K=1e-8,
                             flow_times_s=[0., 1., 2.])
