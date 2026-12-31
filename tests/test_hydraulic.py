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
