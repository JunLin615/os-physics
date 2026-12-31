import json
import unittest

from os_physics import examples, hydraulic


class ReturnTank(unittest.TestCase):
    def setUp(self):
        self.job = examples.load("analysis/layer_contact")
        self.ports = {"tank": {"pressure_Pa": 0.}}
        self.specs = {"tank": dict(initial_K=301., capacity_J_K=2.,
                                   bath_K=291., conductance_W_K=.2)}
        self.branches = [
            dict(a=a, b=b, segments=[dict(face=[wall, 0, "all"], h_W_m2K=800.,
                                           initial_K=t, capacity_J_K=.4)])
            for a, b, wall, t in [("tank", "split", "base", 300.),
                                  ("split", "tank", "cap", 307.),
                                  ("split", "tank", "pad", 297.)]]
        self.branches[0]["pump"] = dict(head_Pa=[200., 0., 0., 200.], curve_Pa_s2_m6=0.)
        self.laws = [dict(seed_K=300., temperature_K=[280., 320.],
                          resistance_Pa_s_m3=[r, r]) for r in (1e9, 3e9, 1.5e9)]

    def run_loop(self, **kwargs):
        return hydraulic.couple(self.job, self.ports, self.branches, 2e6, self.laws,
                                return_tanks=self.specs, tolerance_K=1e-9, **kwargs)

    def test_forward_stop_reverse(self):
        for i in (1, 2):
            self.branches[i]["pump"] = dict(head_Pa=[0., 0., 200., 0.], curve_Pa_s2_m6=0.)
            self.branches[i].update(a="tank", b="split")
        out = self.run_loop()
        json.dumps(out["return_tanks"], allow_nan=False)
        old = 301.
        for j, record in enumerate(out["return_tanks"]["tank"]):
            row = out["layer"]["result"]["history"][j]
            a, b, c = row["coolant_streams"]
            self.assertAlmostEqual(row["imbalance_J"], 0.)
            self.assertAlmostEqual(record["imbalance_J"], 0.)
            self.assertAlmostEqual(sum(s["heat_out_W"] for s in (a, b, c)),
                                   record["return_gain_J"])
            if j == 1:
                self.assertIsNone(record["return_K"])
                expected = (2*old+.2*291.)/2.2
            else:
                if j == 2:
                    mixed = a["outlet_K"]
                    for s in (b, c):
                        self.assertAlmostEqual(s["inlet_K"], record["supply_K"])
                else:
                    mixed = (b["outlet_K"]+2*c["outlet_K"])/3
                    self.assertNotAlmostEqual(b["outlet_K"], c["outlet_K"])
                    self.assertAlmostEqual(a["inlet_K"], record["supply_K"])
                self.assertAlmostEqual(record["return_K"], mixed)
                expected = (2*old+.2*291.+.2*mixed)/2.4
            self.assertAlmostEqual(record["supply_K"], expected)
            old = expected

    def test_two_tanks_reverse_and_global_energy(self):
        self.specs["split"] = dict(initial_K=295., capacity_J_K=.75)
        for branch in self.branches[1:]:
            branch.update(a="tank", b="split",
                          pump=dict(head_Pa=[0., 0., 200., 0.], curve_Pa_s2_m6=0.))
        out = self.run_loop()
        history = out["return_tanks"]
        previous = [301., 295.]
        for j, row in enumerate(out["layer"]["result"]["history"]):
            streams = row["coolant_streams"]
            records = [history[n][j] for n in ("tank", "split")]
            feeds = [[], []] if j == 1 else ([[0], [1, 2]] if j == 2 else [[1, 2], [0]])
            for k, (r, indices) in enumerate(zip(records, feeds)):
                self.assertEqual(r["return_branches"], indices)
                self.assertAlmostEqual(r["imbalance_J"], 0.)
                if indices:
                    a, b, c = [stream["outlet_K"] for stream in streams]
                    mixed = a if indices == [0] else (b + 2*c)/3
                    self.assertAlmostEqual(r["return_K"], mixed)
                    for i in indices:
                        self.assertAlmostEqual(streams[i]["inlet_K"], records[1-k]["supply_K"])
                else:
                    self.assertIsNone(r["return_K"])
            hot, cold = [r["supply_K"] for r in records]
            storage = 2*(hot-previous[0]) + .75*(cold-previous[1])
            self.assertAlmostEqual(storage + .2*(hot-291.), sum(s["heat_out_W"] for s in streams))
            previous = [hot, cold]
        # Moving only the gauge leaves the two physical tanks unchanged.
        self.ports = {"split": {"pressure_Pa": 500.}}
        again = self.run_loop()["return_tanks"]
        for node, rows in history.items():
            for before, after in zip(rows, again[node]):
                self.assertAlmostEqual(before["supply_K"], after["supply_K"])

    def test_storage_away_from_gauge(self):
        self.specs["split"] = self.specs.pop("tank")
        out = self.run_loop()
        a, b, c = out["layer"]["result"]["history"][0]["coolant_streams"]
        self.assertAlmostEqual(a["inlet_K"], (b["outlet_K"]+2*c["outlet_K"])/3)
        self.assertAlmostEqual(b["inlet_K"], out["return_tanks"]["split"][0]["supply_K"])
        self.ports["tank"]["temperature_K"] = 300.
        with self.assertRaisesRegex(ValueError, "closed gauge"):
            self.run_loop()
        self.ports["tank"].pop("temperature_K")
        self.specs["typo"] = self.specs.pop("split")
        with self.assertRaisesRegex(ValueError, "closed gauge"):
            self.run_loop()

    def test_variable_resistance_and_substeps(self):
        self.job.update(carry_friction=True, travel_substeps=2,
                        travel_m=[{"cap": [x, 0.]} for x in (0., .001, .002, .001)])
        self.laws[1]["resistance_Pa_s_m3"] = [4e9, 2e9]
        out = self.run_loop()
        history = out["return_tanks"]["tank"]
        self.assertGreater(len(history), 4)
        self.assertEqual(len(history), len(out["times_s"])-1)
        for i, record in enumerate(history):
            a, b, c = [q[i] for q in out["hydraulic"]["flow_m3_s"]]
            self.assertAlmostEqual(a, b+c, places=18)
            self.assertAlmostEqual(b*(4e9-5e7*(out["outlet_K"][1][i]-280.)), c*1.5e9)
            self.assertAlmostEqual(record["imbalance_J"], 0.)
        self.assertAlmostEqual(sum(r["return_gain_J"]-r["bath_out_J"] for r in history),
                               2*(history[-1]["supply_K"]-301.))

    def test_reject(self):
        with self.assertRaisesRegex(ValueError, "unresolved"):
            self.run_loop(max_iterations=1)
        self.ports["tank"]["temperature_K"] = 300.
        with self.assertRaisesRegex(ValueError, "closed gauge"):
            self.run_loop()

    def test_stopped_makeup_and_command_clock(self):
        self.branches[0]["pump"]["head_Pa"] = 0.
        self.specs["tank"] = dict(
            layers=[dict(initial_K=t, capacity_J_K=1.) for t in (300., 310.)],
            makeup=dict(flow_m3_s=[5e-7, 0.], temperature_K=[290., 305.]))
        out = self.run_loop(flow_times_s=[0., 1.5, 4.])
        self.assertEqual(out["command_index"], [0, 0, 1, 1, 1])
        rows = out["return_tanks"]["tank"]
        # cv*q = 1 W/K, implicit serial displacement with zero axial exchange.
        a, b = 300., 310.
        for r, dt in zip(rows, [1., .5, 0., 0., 0.]):
            a = (a + dt*290)/(1+dt)
            b = (b + dt*a)/(1+dt)
            self.assertAlmostEqual(r["layer_K"][0], a)
            self.assertAlmostEqual(r["supply_K"], b)
            self.assertAlmostEqual(r["makeup_gain_J"], dt*(290-b))
            self.assertAlmostEqual(r["imbalance_J"], 0.)
            self.assertEqual(r["bleed_K"], r["supply_K"] if dt else None)
        self.assertAlmostEqual(sum(r["makeup_m3"] for r in rows), 7.5e-7, places=18)

    def test_layered_reverse_makeup_balance(self):
        for branch in self.branches[1:]:
            branch.update(a="tank", b="split",
                          pump=dict(head_Pa=[0., 0., 200., 0.], curve_Pa_s2_m6=0.))
        self.specs["split"] = dict(
            layers=[dict(initial_K=t, capacity_J_K=1.) for t in (295., 300., 305.)],
            axial_W_K=[.1, .2], makeup=dict(inlet_layer=2, bleed_layer=1,
                                           flow_m3_s=1.5e-7, temperature_K=290.))
        self.specs["tank"]["makeup"] = dict(flow_m3_s=5e-8, temperature_K=308.)
        out = self.run_loop()
        json.dumps(out["return_tanks"], allow_nan=False)
        previous = [295., 300., 305.]
        for i, row in enumerate(out["layer"]["result"]["history"]):
            a, b = [out["return_tanks"][n][i] for n in ("tank", "split")]
            rate = 0. if i == 1 else .2
            x, y, z = b["layer_K"]
            self.assertAlmostEqual(b["interface_m3_s"][0], rate/2e6, places=18)
            self.assertAlmostEqual(b["interface_m3_s"][1], (rate-.3)/2e6, places=18)
            self.assertAlmostEqual(x-previous[0], rate*((b["return_K"] or x)-x)+.1*(y-x))
            self.assertAlmostEqual(y-previous[1], (rate+.1)*(x-y)+(.5-rate)*(z-y))
            self.assertAlmostEqual(z-previous[2], .3*(290.-z)+.2*(y-z))
            self.assertAlmostEqual(b["makeup_gain_J"], .3*(290.-y))
            self.assertAlmostEqual(a["makeup_gain_J"], .1*(308.-a["supply_K"]))
            self.assertAlmostEqual(sum(s["heat_out_W"] for s in row["coolant_streams"]),
                                   sum(r["storage_J"]+r["bath_out_J"]-r["makeup_gain_J"]
                                       for r in (a, b)))
            previous = b["layer_K"]

    def test_makeup_inputs(self):
        for invalid in (dict(flow_m3_s=-1.), dict(flow_m3_s=[0.]),
                        dict(inlet_layer=True), dict(bleed_layer=1), dict(temperature_K=0.)):
            self.specs["tank"]["makeup"] = {**dict(flow_m3_s=0., temperature_K=300.), **invalid}
            with self.assertRaises(ValueError):
                self.run_loop()

    def test_level_fill_drain_and_overturn(self):
        self.branches[0]["pump"]["head_Pa"] = 0.
        self.specs["tank"] = dict(
            area_m2=1e-4, buoyancy=True,
            layers=[dict(initial_K=t, capacity_J_K=1.) for t in (300., 301., 302.)],
            makeup=dict(flow_m3_s=[5e-7, 0., 0., 0.], temperature_K=313.,
                        bleed_layer=0, bleed_m3_s=[0., 5e-7, 0., 0.]))
        records = self.run_loop()["return_tanks"]["tank"]
        # Adding 1 J/K at 313 K triggers complete overturn to 304 K.
        # Draining through the bottom then draws down only the free surface.
        for j, r in enumerate(records):
            self.assertEqual(r["layer_K"], [304.]*3)
            self.assertAlmostEqual(r["level_m"], .015 if j else .020)
            self.assertEqual(r["layer_m3"], [5e-7, 5e-7, 5e-7 if j else 1e-6])
            self.assertAlmostEqual(r["makeup_gain_J"], [313., -304., 0., 0.][j])
            self.assertAlmostEqual(r["storage_J"], r["makeup_gain_J"])
            self.assertAlmostEqual(r["imbalance_J"], 0.)
            flux = [5e-7, -5e-7, 0., 0.][j]
            self.assertEqual(r["interface_m3_s"], [flux, flux])
        self.assertEqual(records[0]["buoyancy_J"], [5., 2.])
        self.assertEqual(records[1]["bleed_m3"], 5e-7)

    def test_partial_overturn_couples_to_channel(self):
        self.specs["tank"] = dict(
            area_m2=1e-4, buoyancy=True, supply_layer=1,
            layers=[dict(initial_K=t, capacity_J_K=c)
                    for t, c in [(310., 1.), (296., 2.), (315., 1.)]],
            makeup=dict(flow_m3_s=5e-8, bleed_m3_s=0., temperature_K=310.))
        out = self.run_loop()
        for i, r in enumerate(out["return_tanks"]["tank"]):
            x, y, z = r["layer_K"]
            self.assertAlmostEqual(x, y)
            self.assertLess(y, z)
            self.assertAlmostEqual(r["imbalance_J"], 0.)
            self.assertAlmostEqual(r["level_m"], .020+.0005*(i+1))
            self.assertEqual(r["buoyancy_J"][1], 0.)
            if i == 0:
                expected = (310.+2*296.+.2*r["return_K"]+.1*310.)/3.3
                self.assertAlmostEqual(y, expected)
                self.assertAlmostEqual(r["buoyancy_J"][0], 2*(y-296.))
                stream = out["layer"]["result"]["history"][0]["coolant_streams"][0]
                self.assertAlmostEqual(stream["inlet_K"], expected)

    def test_level_inputs(self):
        tank = self.specs["tank"]
        tank["makeup"] = dict(flow_m3_s=0., bleed_m3_s=1e-6, temperature_K=300.)
        with self.assertRaisesRegex(ValueError, "area_m2"):
            self.run_loop()
        tank["area_m2"] = 1e-4
        with self.assertRaisesRegex(ValueError, "exhausted at step 0"):
            self.run_loop()

    def columns(self):
        self.branches = self.branches[:1]
        self.laws = self.laws[:1]
        self.branches[0].pop("pump")
        self.ports["split"] = dict(pressure_Pa=[0., 200., 0., 0.])
        self.specs = {name: dict(area_m2=1e-4, gravity_m_s2=10.,
                                 density=dict(temperature_K=[280., 320.], kg_m3=[1000., 1000.]),
                                 initial_K=t, capacity_J_K=c)
                      for name, t, c in (("tank", 310., 4.), ("split", 295., 2.))}

    def test_equalization_and_surface_pressure_reversal(self):
        self.columns()
        result = self.run_loop()
        a, b = 2e-6, 1e-6
        for j, q in enumerate(result["hydraulic"]["flow_m3_s"][0]):
            # Each tank adds dt*rho*g/A = 1e8 Pa s/m³ in backward Euler.
            head = self.ports["split"]["pressure_Pa"][j]
            self.assertAlmostEqual(q, ((a-b)*1e8-head)/1.2e9, places=18)
            a, b = a-q, b+q
            for name, v, surface in (("tank", a, 0.), ("split", b, head)):
                r = result["return_tanks"][name][j]
                self.assertAlmostEqual(r["layer_m3"][0], v, places=18)
                self.assertAlmostEqual(r["hydrostatic_Pa"], 1e8*v)
                self.assertAlmostEqual(result["hydraulic"]["pressure_Pa"][name][j],
                                       surface+r["hydrostatic_Pa"])
                self.assertAlmostEqual(r["imbalance_J"], 0.)
            feed = result["return_tanks"]["tank" if q > 0 else "split"][j]
            stream = result["layer"]["summary"][j]["coolant_streams"][0]
            self.assertAlmostEqual(stream["inlet_K"], feed["supply_K"])

    def test_spill_then_reverse_inertial(self):
        self.columns()
        self.specs["split"]["overflow_m"] = .0105
        self.branches[0].update(inertance_Pa_s2_m3=1e8,
                                pump=dict(head_Pa=0., curve_Pa_s2_m6=1e15))
        result = self.run_loop()
        json.dumps(result["return_tanks"], allow_nan=False)
        prev = 0.
        total = 3e-6
        for j, q in enumerate(result["hydraulic"]["flow_m3_s"][0]):
            a, b = [result["return_tanks"][n][j] for n in ("tank", "split")]
            if not j:
                self.assertAlmostEqual(b["level_m"], .0105)
                self.assertGreater(b["overflow_m3"], 0.)
                self.assertAlmostEqual(b["overflow_m3"], q-5e-8, places=18)
            if j == 1:
                self.assertLess(q, 0.)
                self.assertLess(b["level_m"], .0105)
                self.assertEqual(b["overflow_m3"], 0.)
            total -= b["overflow_m3"]
            self.assertAlmostEqual(a["layer_m3"][0]+b["layer_m3"][0], total, places=18)
            head = self.ports["split"]["pressure_Pa"][j]
            self.assertAlmostEqual(a["hydrostatic_Pa"]-b["hydrostatic_Pa"]-head,
                                   1e9*q+1e8*(q-prev)+1e15*abs(q)*q)
            self.assertAlmostEqual(b["overflow_out_J"], 2e6*b["overflow_m3"]*b["supply_K"])
            stream = result["layer"]["summary"][j]["coolant_streams"][0]
            self.assertAlmostEqual(a["storage_J"]+b["storage_J"]+b["overflow_out_J"],
                                   stream["heat_out_W"])
            prev = q

    def test_density_inversion_and_top_spill(self):
        self.branches[0]["pump"]["head_Pa"] = 0.
        self.specs["tank"] = dict(
            area_m2=1e-4, overflow_m=.015, buoyancy=True,
            density=dict(temperature_K=[280., 300., 320.], kg_m3=[980., 1000., 960.]),
            layers=[dict(initial_K=t, capacity_J_K=1.) for t in (290., 300., 310.)],
            makeup=dict(flow_m3_s=5e-7, inlet_layer=2, temperature_K=314., bleed_m3_s=0.))
        r = self.run_loop()["return_tanks"]["tank"][0]
        self.assertEqual(r["layer_K"], [295., 295., 312.])
        self.assertEqual(r["density_kg_m3"], [995., 995., 976.])
        self.assertAlmostEqual(r["overflow_out_J"], 312.)
        self.assertAlmostEqual(r["storage_J"], 2.)
        self.assertAlmostEqual(r["imbalance_J"], 0.)

    def test_layer_column_and_inputs(self):
        self.columns()
        store = self.specs["tank"]
        store.pop("initial_K")
        store.pop("capacity_J_K")
        store.update(layers=[dict(initial_K=t, capacity_J_K=2.) for t in (288., 309.)],
                     density=dict(temperature_K=[280., 320.], kg_m3=[1100., 900.]))
        for r in self.run_loop()["return_tanks"]["tank"]:
            x, y = r["layer_K"]
            top = r["layer_m3"][1]
            self.assertAlmostEqual(r["hydrostatic_Pa"],
                                   1e5*((2500.-5*x)*1e-6+(2500.-5*y)*top))
            self.assertAlmostEqual(r["imbalance_J"], 0.)
        store["overflow_m"] = .005
        with self.assertRaisesRegex(ValueError, "overflow_m"):
            self.run_loop()
        store.pop("overflow_m")
        store["density"]["temperature_K"] = [295., 320.]
        with self.assertRaisesRegex(ValueError, "outside density"):
            self.run_loop()
        store.pop("density")
        with self.assertRaisesRegex(ValueError, "give tank density"):
            self.run_loop()

    def test_elevated_columns_with_delayed_spill(self):
        self.columns()
        self.specs["tank"].update(base_m=.002, line_density_kg_m3=1000.)
        self.specs["split"].update(base_m=-.001, line_density_kg_m3=1000.,
                                   overflow_m=.0105, overflow_m2_s=1e-4)
        result = self.run_loop()
        a, b = 2e-6, 1e-6
        for j, q in enumerate(result["hydraulic"]["flow_m3_s"][0]):
            left, right = [result["return_tanks"][n][j] for n in ("tank", "split")]
            head = self.ports["split"]["pressure_Pa"][j]
            if not j:
                # Half the excess remains, giving 50 MPa s/m³ downstream.
                self.assertAlmostEqual(q, 127.5/1.15e9, places=18)
                self.assertGreater(right["level_m"], .0105)
            if j == 1:
                self.assertLess(q, 0.)
                self.assertEqual(right["overflow_m3"], 0.)
            spill = max(0., b+q-1.05e-6)/2
            a, b = a-q, b+q-spill
            self.assertAlmostEqual(right["overflow_m3"], spill, places=18)
            self.assertAlmostEqual(right["surface_m"], b/1e-4-.001)
            self.assertAlmostEqual(left["elevation_head_Pa"], 20.)
            self.assertAlmostEqual(q*1e9, (a-b)*1e8+30.-head)
            stream = result["layer"]["summary"][j]["coolant_streams"][0]
            self.assertAlmostEqual(stream["heat_out_W"], left["storage_J"]+right["storage_J"]
                                   + 2e6*spill*right["supply_K"])

    def test_initial_spill_relaxes_without_pump(self):
        self.branches[0]["pump"]["head_Pa"] = 0.
        tank = self.specs["tank"]
        tank.update(overflow_m=.005, overflow_m2_s=3.e-4, area_m2=1.e-4)
        for j, row in enumerate(self.run_loop()["return_tanks"]["tank"]):
            self.assertAlmostEqual(row["level_m"], .005+.005/4**(j+1))
            self.assertAlmostEqual(row["overflow_m3"], (row["level_m"]-.005)*3e-4, places=18)
            self.assertAlmostEqual(row["imbalance_J"], 0.)
        tank.pop("overflow_m")
        with self.assertRaisesRegex(ValueError, "overflow_m"):
            self.run_loop()
        self.columns()
        self.specs["tank"]["base_m"] = .02
        with self.assertRaisesRegex(ValueError, "line_density"):
            self.run_loop()

    def test_expose_and_refill(self):
        self.branches[0]["pump"]["head_Pa"] = 0.
        self.specs["tank"] = dict(
            area_m2=1e-4, expose_layers=True,
            layers=[dict(initial_K=t, capacity_J_K=1.) for t in (290., 300., 310.)],
            makeup=dict(flow_m3_s=[0., 0., 1.25e-6, 0.], bleed_m3_s=[1.25e-6, 0., 0., 0.],
                        temperature_K=304., inlet_layer=2))
        rows = self.run_loop()["return_tanks"]["tank"]
        self.assertEqual([r["surface_layer"] for r in rows], [0, 0, 2, 2])
        self.assertEqual(rows[0]["layer_K"], [300., None, None])
        self.assertEqual(rows[0]["interface_m3_s"], [-1.e-6, -5.e-7])
        self.assertEqual(rows[1]["interface_m3_s"], [0., 0.])
        self.assertEqual(rows[2]["interface_m3_s"], [-2.5e-7, -7.5e-7])
        self.assertEqual(rows[2]["layer_K"], [302., 304., 304.])
        for r in rows:
            self.assertAlmostEqual(r["imbalance_J"], 0.)

    def test_exposed_density_column(self):
        self.columns()
        store = self.specs["tank"]
        del store["initial_K"], store["capacity_J_K"]
        store.update(expose_layers=True, axial_W_K=.1, buoyancy=True,
                     layers=[dict(initial_K=t, capacity_J_K=c)
                             for t, c in [(299., 2.), (300., 1.9), (301., .1)]],
                     density=dict(temperature_K=[280., 320.], kg_m3=[1100., 900.]))
        store["layers"][-1].update(bath_K=290., conductance_W_K=.02)
        out = self.run_loop()
        first = out["return_tanks"]["tank"][0]
        self.assertEqual(first["surface_layer"], 1)
        self.assertEqual(first["layer_bath_out_J"][-1], 0.)
        self.assertIsNone(first["density_kg_m3"][-1])
        self.assertEqual(out["return_tanks"]["tank"][1]["surface_layer"], 2)
        for j, row in enumerate(out["return_tanks"]["tank"]):
            p = sum((2500.-5*t)*v*1.e5 for t, v in zip(row["layer_K"], row["layer_m3"]) if v)
            self.assertAlmostEqual(out["hydraulic"]["pressure_Pa"]["tank"][j], p)
            self.assertAlmostEqual(row["imbalance_J"], 0.)

    def test_fixed_pickup_interlock_empty_refill(self):
        self.branches[0]["pump"]["head_Pa"] = 200.
        self.specs["tank"] = dict(
            area_m2=1e-4, pickup_m=.0075,
            layers=[dict(initial_K=t, capacity_J_K=1.) for t in (290., 300., 310.)],
            makeup=dict(flow_m3_s=[0., 0., 2e-6, 0.], bleed_m3_s=[2e-6, 2e-6, 0., 0.],
                        temperature_K=304., inlet_layer=2))
        result = self.run_loop()
        rows = result["return_tanks"]["tank"]
        json.dumps(rows, allow_nan=False)
        self.assertEqual(result["times_s"],
                         [0., .25, .375, .5, .75, 1., 2., 2.25, 2.375, 2.5, 3., 4.])
        self.assertEqual(result["pump_interlock"], [False]*2+[True]*6+[False]*3)
        for i, row in enumerate(rows):
            self.assertAlmostEqual(row["imbalance_J"], 0.)
            self.assertEqual(row["pickup_dry"], result["pump_interlock"][i])
            self.assertAlmostEqual(result["hydraulic"]["flow_m3_s"][0][i],
                                   0. if row["pickup_dry"] else 1.e-7, places=18)
        self.assertEqual(rows[3]["layer_K"], [None]*3)
        self.assertEqual(rows[6]["layer_K"], [304., None, None])
        self.assertAlmostEqual(sum(r["air_m3"] for r in rows), 2.5e-6, places=18)
        self.assertAlmostEqual(sum(r["bleed_m3"] for r in rows), 1.5e-6, places=18)

    def test_raised_bleed_and_partial_air(self):
        self.specs["tank"] = dict(
            area_m2=1e-4, pickup_m=.006, initial_K=300., capacity_J_K=2.,
            makeup=dict(flow_m3_s=[0., 2e-7], bleed_m3_s=1e-6, temperature_K=310., bleed_m=.005))
        self.branches[0]["pump"]["head_Pa"] = 200.
        result = self.run_loop(flow_times_s=[0., 1.5, 4.])
        rows = result["return_tanks"]["tank"]
        self.assertEqual(result["command_index"], [0, 0, 0, 0, 1, 1, 1])
        self.assertAlmostEqual(rows[-1]["level_m"], .005)
        self.assertAlmostEqual(rows[-1]["air_m3"], 8e-7, places=18)
        self.assertAlmostEqual(rows[-1]["bleed_m3"], 2e-7, places=18)
        for row in rows:
            self.assertAlmostEqual(row["imbalance_J"], 0.)

    def test_bottom_drain_empty_throughflow(self):
        from os_physics._return_tank import Tank
        times = [0., 1., 2.]
        tank = Tank(dict(area_m2=1., pickup_m=0., initial_K=300., capacity_J_K=1.,
                         makeup=dict(flow_m3_s=[0., .25], bleed_m3_s=1., temperature_K=290.)),
                    1., [0, 1], 2)
        tank.sample(times, tank.events(times))
        args = ("tank", [], [{"coolant_streams": []}]*2, [1., 1.])
        _, tank.state = tank.history(*args)
        rows, _ = tank.history(*args)
        self.assertEqual(rows[0]["storage_J"], -300.)
        self.assertEqual(rows[1]["bleed_K"], 290.)
        self.assertEqual(rows[1]["air_m3"], .75)
        self.assertEqual(rows[1]["imbalance_J"], 0.)

    def test_pickup_rim_events(self):
        from math import exp, log
        from os_physics._return_tank import Tank
        for finite in [False, True]:
            spec = dict(area_m2=1., pickup_m=2.5, overflow_m=2., initial_K=300.,
                        capacity_J_K=1., makeup=dict(flow_m3_s=[1., 0.], bleed_m3_s=[0., 1.],
                                                    temperature_K=300.))
            if finite:
                spec["overflow_m2_s"] = 1.
            path = Tank(spec, 1., [0, 1], 2).events([0., 3., 6.])
            times = sorted(path[0]+[1.5])
            index = [int(t > 3.) for t in times[1:]]
            tank = Tank(spec, 1., index, 2)
            tank.sample(times, path)
            steps = [b-a for a, b in zip(times, times[1:])]
            rows, _ = tank.history("t", [], [{"coolant_streams": []}]*len(steps), steps)
            for r in rows:
                self.assertAlmostEqual(r["imbalance_J"], 0.)
            if finite:
                # Rise to 3-exp(-2), then fall with a 1 m³/s drain.
                self.assertAlmostEqual(times[3], 1.+log(2.))
                self.assertAlmostEqual(times[-2], 5.+log(2.-exp(-2.)))
                self.assertAlmostEqual(rows[1]["level_m"], 3.-exp(-.5))
                self.assertAlmostEqual(rows[1]["overflow_m3"], exp(-.5)-.5)
                self.assertFalse(rows[3]["pickup_dry"])
            else:
                self.assertEqual(times, [0., 1., 1.5, 3., 5., 6.])
                self.assertTrue(all(r["pickup_dry"] for r in rows))
                self.assertEqual(sum(r["overflow_out_J"] for r in rows), 600.)

    def test_vented_drain(self):
        self.branches[0]["pump"]["head_Pa"] = 200.
        self.specs["tank"] = dict(area_m2=1e-4,pickup_m=.0025,
            layers=[dict(initial_K=t,capacity_J_K=1.) for t in (299.,301.)],
            vented_drain=dict(effective_m2=2e-6,gravity_m_s2=8.,height_m=0.,roof_m=.02))
        result = self.run_loop()
        rows = result["return_tanks"]["tank"]
        self.assertAlmostEqual(sum(r["vent_in_m3"] for r in rows),1e-6,places=18)
        self.assertEqual(rows[-1]["layer_K"],[None,None])
        for t,row in zip(result["times_s"][1:],rows):
            root = max(0.,.1-.04*t)
            self.assertAlmostEqual(row["level_m"],root**2,places=14)
            self.assertAlmostEqual(row["headspace_m3"],(.02-root**2)*1e-4,places=18)
            self.assertAlmostEqual(row["outlet_end_m3_s"],8e-6*root,places=18)
            self.assertEqual(row["air_m3"],0.)
            self.assertEqual(row["pickup_dry"],t>1.25+1e-12)
            self.assertAlmostEqual(row["imbalance_J"],0.)

    def test_raised_vented_outlet(self):
        spec = self.specs["tank"]
        spec.update(area_m2=1e-4,pickup_m=.0025,
                    vented_drain=dict(effective_m2=2e-6,gravity_m_s2=8.,height_m=.0075,roof_m=.02))
        rows = self.run_loop()["return_tanks"]["tank"]
        self.assertAlmostEqual(rows[-1]["level_m"],.0075)
        self.assertAlmostEqual(sum(r["bleed_m3"] for r in rows),2.5e-7,places=18)
        spec.update(makeup={})
        with self.assertRaisesRegex(ValueError,"vented_drain"):
            self.run_loop()
