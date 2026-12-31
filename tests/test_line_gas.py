import json
import math
import unittest

from os_physics import line_cycle
from test_line_cycle import backed


def cycle():
    job = backed()
    job.update(gas_network=True)
    a,b = job["reservoirs"]
    a.update(expose_m3=9.9e-6, immerse_m3=9.98e-6,
             wall_K=320, wall_capacity_J_K=1, gas_wall_W_K=.005)
    b.update(expose_m3=6e-6)
    c,d = job["commands"]
    c.update(pump_Pa=[4000,-2000],duration_s=.5)
    d.update(pump_Pa=[-2000,6000])
    return job


class ClosedGas(unittest.TestCase):
    def test_trip(self):
        job = cycle()
        for side in (0,1):
            if side:
                job["reservoirs"].reverse()
                for cmd in job["commands"]:
                    cmd["pump_Pa"].reverse()
            rows = line_cycle.solve(**job)["steps"]
            json.dumps(rows,allow_nan=False)
            self.assertEqual([s["gas_network"]["event"] for s in rows],
                             ["trip", None, "fill", "trip", "reverse", None])
            a,b,c,d,e,f = rows
            self.assertAlmostEqual(a["port_in_m3"][side],1e-7,16)
            self.assertAlmostEqual(d["port_in_m3"][side],-8e-8,16)
            self.assertEqual(b["gas_network"]["connected_ends"],[side])
            self.assertEqual(b["gas_Pa"],b["reservoirs"][side]["gas_Pa"])
            self.assertGreater(b["gas_nR_in_J_K"],0)
            self.assertAlmostEqual(b["gas_nR_in_J_K"],-c["gas_nR_in_J_K"],14)
            self.assertTrue(d["reservoirs"][side]["wet"])
            self.assertLess(e["port_in_m3"][side],0)
            self.assertGreater(f["port_in_m3"][side],0)
            for s in rows:
                self.assertAlmostEqual(s["mechanical_residual_J"],0,11)
                self.assertAlmostEqual(s["gas_network"]["inventory_error_J_K"],0,14)
                self.assertAlmostEqual(s["gas_network"]["energy_error_J"],0,11)
                self.assertAlmostEqual(s["exchange_error_J"],0,8)
                self.assertAlmostEqual(s["imbalance_J"],0,8)
                self.assertAlmostEqual(s["vent_energy_in_J"],0)
            self.assertAlmostEqual(sum(s["gas_network"]["wall_in_J"][side] for s in rows),
                                   320-f["reservoirs"][side]["wall_K"],11)

    def test_fixed_volume(self):
        # Common temperature difference decays with UA*(1/Cg+1/Cw).
        job = backed()
        job.update(gas_network=True)
        for a in job["reservoirs"]:
            a.update(wall_K=340,wall_capacity_J_K=1,gas_wall_W_K=.02)
        for c in job["commands"]:
            c.update(pump_Pa=[0,0])
        cg = 4/(300*.4)
        for s in line_cycle.solve(**job)["steps"]:
            a = s["reservoirs"][0]
            delta = 40*math.exp(-.02*(1+1/cg)*s["time_s"])
            self.assertAlmostEqual(a["wall_K"]-a["gas_K"],delta,8)
            self.assertAlmostEqual(a["gas_Pa"],1e5*a["gas_K"]/300,8)

    def test_pocket_mixing(self):
        job = backed()
        job.update(gas_network=True,liquid_m3=[1e-6]*2,gas_Pa=120000,gas_K=400)
        for a in job["reservoirs"]:
            a.update(liquid_m3=8e-6,wet=False)
        # Two 42 mL headspaces and the 2 mL pocket undergo rigid free mixing.
        p = (84*1e5+2*120000)/86
        t = p*86/(84*1e5/300+2*120000/400)
        for s in line_cycle.solve(**job)["steps"]:
            for a in s["reservoirs"]:
                self.assertAlmostEqual(a["gas_Pa"],p,8)
                self.assertAlmostEqual(a["gas_K"],t,10)
            self.assertEqual(s["port_in_m3"],[0.,0.])

    def test_isolated(self):
        job = backed()
        job.update(liquid_m3=[1e-6]*2,commands=job["commands"][:1])
        job["commands"][0].update(pump_Pa=[5000]*2)
        a, = line_cycle.solve(**job)["steps"]
        b, = line_cycle.solve(**job,gas_network=True)["steps"]
        self.assertAlmostEqual(a["gas_Pa"],b["gas_Pa"],5)
        self.assertAlmostEqual(a["gas_work_in_J"],b["gas_work_in_J"],10)
        job["commands"][0].update(purge=True)
        with self.assertRaisesRegex(ValueError,"purge"):
            line_cycle.solve(**job,gas_network=True)
