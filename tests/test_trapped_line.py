import json
import unittest
from tempfile import TemporaryDirectory

from os_physics import examples, lens_cooling


def case():
    job = examples.load("analysis/chamber_loop")
    cooling = job["cooling"]
    sealed = cooling["sealed"]
    sealed.update(gamma=1.4,moving_layers=True)
    cooling["branches"][0]["pump"].update(reversible=True,head_Pa=[1000,-1000])
    sealed["trapped_lines"] = [dict(capacity_m3=1e-4,elevation_m=.13,
        gas_K=300,gas_Pa=100000,gas_bath_K=310,gas_bath_W_K=.03,
        legs=[dict(port=port,liquid_m3=3e-5,reserve_m3=5e-6,temperature_K=295,
                   resistance_Pa_s_m3=4e8,gas_liquid_W_K=.1,
                   pump=dict(head_Pa=head,reversible=True,curve_Pa_s2_m6=1e11,
                             drive_efficiency=.8))
              for port,head in zip(["low","high"],[[5000,-5000],[-3000,3000]])])]
    return job


class Trapped(unittest.TestCase):
    def test_exchange(self):
        job = case()
        result = lens_cooling.thermal_loop(**job)
        json.dumps(result,allow_nan=False)
        old_v,old_pv = 4e-5,4.
        for i,step in enumerate(result["steps"]):
            row = step["cooling"]["sealed"]
            line = row["trapped_lines"][0]
            self.assertGreater((-1)**i*line["legs"][0]["flow_m3_s"],0)
            self.assertLess((-1)**i*line["legs"][1]["flow_m3_s"],0)
            # The first drive is backdriven despite its positive setting.
            net = step["cooling"]["network"]
            a,b = row["tanks"].values()
            self.assertLess(net["flow_m3_s"][0][0],0)
            self.assertAlmostEqual(1e8*net["flow_m3_s"][0][0],
                                   a["head_Pa"]-b["head_Pa"]+1000*(-1)**i)
            self.assertAlmostEqual(line["gas_bath_in_J"],.03*(310-line["gas_K"]))
            for j,(leg,tank) in enumerate(zip(line["legs"],row["tanks"].values())):
                q = leg["flow_m3_s"]
                head = (5000 if j==0 else -3000)*(-1)**i
                self.assertAlmostEqual(tank["head_Pa"]+head-1300-line["gas_Pa"],
                                       4e8*q+1e11*q*abs(q))
                self.assertAlmostEqual(leg["gas_to_liquid_J"],
                                       .1*(line["gas_K"]-leg["temperature_K"]))
                self.assertAlmostEqual(leg["drive_input_J"],head*q/.8)
            self.assertAlmostEqual(line["gas_work_in_J"],2.5*old_pv*(
                (old_v/line["gas_m3"])**.4-1),12)
            old_v = line["gas_m3"]
            old_pv = old_v*line["gas_Pa"]
            self.assertAlmostEqual(sum(t["level_m"]*.01 for t in row["tanks"].values())
                                   +sum(l["liquid_m3"] for l in line["legs"]),.00206,14)
            self.assertAlmostEqual(line["gas_Pa"]*line["gas_m3"]/line["gas_K"],4/300,13)
            self.assertAlmostEqual(line["gas_imbalance_J"],0,12)
            net = step["thermal"]["intervals"][0]["stored_J"]
            for leg,tank in zip(line["legs"],row["tanks"].values()):
                self.assertAlmostEqual(leg["imbalance_J"],0,10)
                self.assertAlmostEqual(leg["mechanical_residual_J"],0,12)
                net += leg["stored_J"]+tank["stored_J"]
                net += tank["gas_stored_J"]-tank["gas_work_in_J"]
            net += line["gas_stored_J"]-line["gas_work_in_J"]-line["gas_bath_in_J"]
            self.assertAlmostEqual(net,10,7)
        with TemporaryDirectory() as d:
            args = dict(revision="test",source="synthetic",frame="bench")
            lens_cooling.stream_loop(d+"/state",job,budget=1,**args)
            end = lens_cooling.stream_loop(d+"/state",job,resume=True,**args)
            self.assertEqual(end["temperature_K"],result["temperature_K"])
            self.assertEqual(end["totals"],result["totals"])

    def test_reserve_and_recovery(self):
        job = case()
        legs = job["cooling"]["sealed"]["trapped_lines"][0]["legs"]
        legs[1].update(reserve_m3=2.9e-5)
        legs[1]["pump"]["head_Pa"] = [10,0]
        row = lens_cooling.thermal_loop(**job)["steps"][0]["cooling"]["sealed"]
        leg = row["trapped_lines"][0]["legs"][1]
        self.assertEqual(leg["liquid_m3"],2.9e-5)
        self.assertAlmostEqual(leg["drive_input_J"],-1e-6*10*.8,14)
        self.assertGreater(leg["throttle_J"],0)
        self.assertAlmostEqual(leg["mechanical_residual_J"],0,13)

    def test_invalid(self):
        job = case()
        job["cooling"]["sealed"]["tanks"]["warm"]["ports_m"]["high"] = .11
        with self.assertRaisesRegex(ValueError,"submerged"):
            lens_cooling.thermal_loop(**job)
        job = case()
        del job["cooling"]["branches"][0]["pump"]["reversible"]
        with self.assertRaisesRegex(ValueError,"nonnegative"):
            lens_cooling.thermal_loop(**job)

    def test_reversible_pump(self):
        from os_physics import hydraulic
        branch = dict(a="a",b="b",resistance_Pa_s_m3=2e9,
                      pump=dict(head_Pa=[300,-300],reversible=True,
                                drive_efficiency=.75,curve_Pa_s2_m6=0.),
                      segments=[dict(face=["base",0,"all"],h_W_m2K=500.,
                                     capacity_J_K=1.,initial_K=300.)])
        ports = {k:dict(pressure_Pa=0.,temperature_K=300.) for k in ("a","b")}
        result = hydraulic.solve(ports,[branch],4e6,intervals=2)
        self.assertEqual(result["flow_m3_s"][0],[1.5e-7,-1.5e-7])
        for w in result["drive_input_W"][0]:
            self.assertAlmostEqual(w,.00006,15)

    def test_known_compression(self):
        # Invert two independent adiabats for an exact one-mL stroke per end.
        job = case()
        job["network"]["times_s"] = [0,1]
        c = job["cooling"]
        del c["branches"][0]["pump"]
        s = c["sealed"]
        s["tanks"]["warm"]["base_m"] = 0
        line = s["trapped_lines"][0]
        del line["gas_bath_K"],line["gas_bath_W_K"]
        line.update(elevation_m=.1)
        pocket = 1e5*(40/38)**1.4
        receiver = 1e5*(1000/1001)**1.4
        for leg in line["legs"]:
            del leg["gas_liquid_W_K"]
            leg["pump"].update(head_Pa=pocket-receiver+1+400,curve_Pa_s2_m6=0.)
        row = lens_cooling.thermal_loop(**job)["steps"][0]["cooling"]["sealed"]
        gas = row["trapped_lines"][0]
        self.assertAlmostEqual(gas["gas_Pa"],pocket,7)
        self.assertAlmostEqual(gas["gas_K"],300*(40/38)**.4,10)
        self.assertAlmostEqual(gas["gas_work_in_J"],(pocket*38e-6-4)/.4,12)
        for tank,leg in zip(row["tanks"].values(),gas["legs"]):
            self.assertAlmostEqual(tank["gas_Pa"],receiver,7)
            self.assertAlmostEqual(leg["liquid_m3"],31e-6,15)

    def test_wall_exchange(self):
        job = case()
        # Auxiliary node 3 (joint index 4) has only the new leg contact.
        network = job["network"]
        network["initial_K"].append(320)
        network["capacity_J_K"].append(2)
        network["power_W"].append(0)
        leg = job["cooling"]["sealed"]["trapped_lines"][0]["legs"][0]
        leg.update(wall_node=3,wall_W_K=1.)
        old = 320.
        for step in lens_cooling.thermal_loop(**job)["steps"]:
            row = step["cooling"]["sealed"]["trapped_lines"][0]["legs"][0]
            wall = step["thermal"]["temperature_K"][4]
            self.assertAlmostEqual(row["wall_in_J"],2*(old-wall),9)
            self.assertAlmostEqual(row["wall_in_J"],wall-row["temperature_K"],11)
            self.assertAlmostEqual(row["imbalance_J"],0,9)
            self.assertAlmostEqual(row["wall_coupling_error_J"],0,9)
            old = wall
