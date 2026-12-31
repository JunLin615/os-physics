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
