import json
import unittest
from tempfile import TemporaryDirectory
from os_physics import examples, lens_cooling


def case():
    job = examples.load("analysis/chamber_loop")
    job["network"]["times_s"] = [0,1,2,3,4]
    s = job["cooling"]["sealed"]
    s.update(gamma=1.4,moving_layers=True)
    s["tanks"]["cold"]["ports_m"]["low"] = .0495
    s["tanks"]["warm"]["ports_m"]["high"] = .14
    job["cooling"]["branches"][0].update(front_m3=1e-5,
        pump=dict(head_Pa=[10000,0,0,4000],curve_Pa_s2_m6=1e9,drive_efficiency=.8))
    return job


class PressureFront(unittest.TestCase):
    def test_drain(self):
        job = case()
        whole = lens_cooling.thermal_loop(**job)
        json.dumps(whole,allow_nan=False)
        rows = [step["cooling"]["sealed"] for step in whole["steps"]]
        lines = [row["fronts"]["0"] for row in rows]
        self.assertEqual([l["fill_fraction"] for l in lines[:3]],[1.,0.,0.])
        self.assertTrue(0 < lines[-1]["fill_fraction"] < 1.)
        self.assertGreater(lines[0]["delivered_m3"],0.)
        self.assertGreater(lines[1]["throttle_J"],0.)
        self.assertEqual(lines[2]["branch_m3"],0.)
        self.assertEqual(rows[2]["blocked_branches"],[1,0])
        for i,(row,line) in enumerate(zip(rows,lines)):
            a,b = row["tanks"].values()
            q = line["branch_m3"]
            if i != 2:
                d = a["head_Pa"]-b["gas_Pa"]-1900
                head = job["cooling"]["branches"][0]["pump"]["head_Pa"][i]
                self.assertAlmostEqual(d+head,1e8*q+1e9*q*abs(q)+line["throttle_J"]/q)
                self.assertAlmostEqual(line["drive_input_J"],q*head/.8)
            self.assertAlmostEqual(line["mechanical_residual_J"],0.,12)
            self.assertAlmostEqual(.01*(a["level_m"]+b["level_m"])+line["liquid_m3"],.002,14)
            self.assertAlmostEqual(a["gas_nR_J_K"]+b["gas_nR_J_K"],201/300,11)
            self.assertAlmostEqual(line["imbalance_J"],0.)
            for tank in (a,b):
                self.assertAlmostEqual(tank["gas_work_in_J"],
                                       tank["tank_boundary_J"]+tank["line_boundary_J"],10)
            heat = whole["steps"][i]["thermal"]["intervals"][0]["stored_J"]
            self.assertAlmostEqual(heat+line["stored_J"]+sum(t["stored_J"]+
                t["gas_stored_J"]-t["gas_work_in_J"] for t in (a,b)),10)
        low = rows[0]["port_layer_weights"]["low"]
        # Port 49.5 mm crosses the interface when level reaches 99 mm.
        self.assertAlmostEqual(dict(low)[0],1e-5/lines[0]["branch_m3"])
        with TemporaryDirectory() as d:
            args = dict(revision="test",source="synthetic",frame="bench")
            lens_cooling.stream_loop(d+"/state",job,budget=2,**args)
            end = lens_cooling.stream_loop(d+"/state",job,resume=True,**args)
            self.assertEqual(end["temperature_K"],whole["temperature_K"])
            self.assertEqual(end["totals"],whole["totals"])

    def test_submerged(self):
        job = case()
        job["cooling"]["sealed"]["tanks"]["warm"]["ports_m"]["high"] = .09
        with self.assertRaisesRegex(ValueError,"dry spill"):
            lens_cooling.thermal_loop(**job)

    def test_isothermal_solid(self):
        from os_physics import solid_loop
        job = solid_loop.example()
        fixture = case()
        job.update(cooling=fixture["cooling"],network=fixture["network"])
        job["heaters"][0]["power_W"] = [3,0,0,0]
        del job["cooling"]["sealed"]["gamma"]
        result = solid_loop.solve(**job)
        for step in result["steps"]:
            row = step["cooling"]["sealed"]
            a,b = row["tanks"].values()
            self.assertAlmostEqual(a["gas_PV_J"]+b["gas_PV_J"],201)
            line = row["fronts"]["0"]
            self.assertAlmostEqual(line["imbalance_J"],0.)
