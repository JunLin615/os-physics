"""Synthetic opposing liquid fronts and connected gas chambers."""
import json
from tempfile import TemporaryDirectory
import unittest

from os_physics import parallel_cycle
from test_manifold_cycle import manifold


def cushions():
    job = manifold()
    cfg = job["manifold"]
    cfg["reservoirs"][0].update(lower_m3=4e-6,lower_K=320,upper_K=300,temperature_K=308,
                                expansion_per_K=.001,density_reference_K=300,overturn_m3_s=1e-6)
    cfg["cushions"] = dict(
        plenum=dict(volume_m3=5e-6,gas_Pa=101000,gas_K=299),
        tank_conductance_J_K_s_Pa=[1e-8,2e-8],
        ends=[[dict(liquid_m3=1e-6,gas_Pa=p,gas_K=t,conductance_J_K_s_Pa=2e-7)
               for p,t in [(104000,289),(96000,311)]],None])
    return job


class Cushions(unittest.TestCase):
    def test_opposing(self):
        job = cushions()
        rows = json.loads(json.dumps(parallel_cycle.solve(**job),allow_nan=False))["steps"]
        first = rows[0]
        self.assertEqual(first["gas_network"]["event"],"reverse")
        self.assertLess(first["branches"][0]["port_in_m3"][0],0.)
        self.assertGreater(first["branches"][1]["port_in_m3"][0],0.)
        self.assertGreater(first["branches"][0]["port_in_m3"][1],0.)
        self.assertLess(first["branches"][1]["port_in_m3"][1],0.)
        self.assertGreater(first["returned_m3"][0],0.)
        self.assertGreater(first["withdrawn_m3"][0],0.)
        self.assertLess(first["cushions"]["plenum"]["gas_Pa"],101000)
        def height_energy(a):
            lo = a["lower_m3"]
            hi = a["liquid_m3"]-lo
            return sum(v*1e4*(1-.001*(temp-300))*(-.1+height) for v,temp,height in
                       [(lo,a["lower_K"],lo/2e-4),(hi,a["upper_K"],(lo+.5*hi)/1e-4)])
        old = job["manifold"]["reservoirs"][0]
        for row in rows:
            new = row["reservoirs"][0]
            self.assertAlmostEqual(new["potential_change_J"],height_energy(new)-height_energy(old),15)
            old = new
            gas = row["gas_network"]
            self.assertAlmostEqual(gas["inventory_error_J_K"],0.,14)
            self.assertAlmostEqual(gas["energy_error_J"],0.,12)
            for key in ("thermal_error_J","system_error_J","mechanical_error_J","loss_error_J"):
                self.assertAlmostEqual(row[key],0.,9)
            self.assertAlmostEqual(sum(a["liquid_m3"] for a in row["reservoirs"]+row["branches"]),26e-6,17)
            for b in row["branches"]:
                self.assertAlmostEqual(b["volume_error_m3"],0.,18)
        with TemporaryDirectory() as d:
            args = dict(source="synthetic",revision="cushions")
            first = parallel_cycle.stream(d+"/r",job,**args,budget=1)
            tail = parallel_cycle.stream(d+"/r",job,**args,resume=True)
            self.assertEqual(first["steps"]+tail["steps"],rows)

    def test_rigid_donor(self):
        job = cushions()
        cfg = job["manifold"]
        cfg["cushions"]["ends"][1] = cfg["cushions"]["ends"][0]
        cfg["commands"] = [dict(duration_s=.6,pump_Pa=[0,0],conductance_fraction=[0,0])]
        first = parallel_cycle.solve(**job)["steps"][0]
        self.assertEqual(first["withdrawn_m3"],[0.,0.])
        a,b,c,d = first["cushions"]["nodes"]
        self.assertAlmostEqual(a["gas_Pa"],c["gas_Pa"],8)
        self.assertLess(a["gas_Pa"],104000)
        ratio = a["gas_Pa"]/104000
        self.assertAlmostEqual(ratio,(ratio*289/a["gas_K"])**1.4,10)

    def test_seal(self):
        job = cushions()
        cfg = job["manifold"]
        cfg["cushions"]["ends"][0][0]["liquid_m3"] = 1e-9
        output = parallel_cycle.solve(**job)
        self.assertFalse(output["complete"])
        final = output["steps"][-1]
        self.assertEqual(final["gas_network"]["event"],"seal")
        self.assertAlmostEqual(final["branches"][0]["port_in_m3"][0],-1e-9,17)
        cfg["gas_bypass"] = True
        with self.assertRaisesRegex(ValueError,"sealed cushions"):
            parallel_cycle.solve(**job)


def returns():
    job = cushions()
    cfg = job["manifold"]
    cfg["cushions"].update(return_checks=True)
    for i,a in enumerate(cfg["reservoirs"]):
        a.update(expose_m3=1e-5-(i+1)*5e-9,immerse_m3=1e-5-2e-9)
    cfg["commands"] = [dict(duration_s=.02,pump_Pa=[8000,8000]),
                       dict(duration_s=.58,pump_Pa=[0,0])]
    return job


class ReturnChecks(unittest.TestCase):
    def test_independent_trip_and_reset(self):
        job = returns()
        with TemporaryDirectory() as d:
            args = dict(source="synthetic",revision="checks")
            first = parallel_cycle.stream(d+"/r",job,**args,budget=2)
            self.assertTrue(first["pickup_exposed"])
            tail = parallel_cycle.stream(d+"/r",job,**args,resume=True)
        self.assertTrue(tail["complete"])
        rows = first["steps"] + tail["steps"]
        self.assertEqual([r["gas_network"]["switched_pickups"] for r in rows[:3]],[[1],[0],[0]])
        self.assertEqual(rows[2]["gas_network"]["isolated_pickups"],[0,1])
        self.assertAlmostEqual(rows[2]["port_in_m3"][0],-3e-9,17)
        self.assertEqual(rows[2]["branches"][1]["port_in_m3"],[0.,0.])
        self.assertTrue(any(r["gas_network"]["isolated_pickups"] == [1] and
                            r["gas_network"]["switched_pickups"] == [1] for r in rows))
        for row in rows:
            isolated = row["gas_network"]["isolated_pickups"]
            for i in isolated:
                self.assertEqual(row["withdrawn_m3"][i],0.)
                self.assertEqual(row["pressure_budget"][i]["pump_work_J"],0.)
            self.assertAlmostEqual(row["mechanical_error_J"],0.,10)
            self.assertAlmostEqual(row["system_error_J"],0.,8)
