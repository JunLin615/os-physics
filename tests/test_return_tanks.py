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
