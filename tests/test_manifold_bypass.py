"""Synthetic closed headers, float interlock and independent inventory references."""
import json
from math import fsum
from tempfile import TemporaryDirectory
import unittest

from os_physics import parallel_cycle
from test_manifold_cycle import manifold


def vented():
    job = manifold()
    header = job["manifold"]
    header.update(gas_bypass=True,commands=[
        dict(duration_s=.2,pump_Pa=[4000,-2000]),
        dict(duration_s=.4,pump_Pa=[-2000,6000],conductance_fraction=[.25,1])])
    header["reservoirs"][0].update(expose_m3=9.95e-6,immerse_m3=9.99e-6,
        lower_m3=5e-6,lower_K=300.,upper_K=316.,mix_W_K=.2,convective_adjustment=True)
    job["lines"][0].update(log_resistance_per_K=-.01)
    return job


class Bypass(unittest.TestCase):
    def test_float(self):
        job = vented()
        run = json.loads(json.dumps(parallel_cycle.solve(**job),allow_nan=False))
        self.assertTrue(run["complete"])
        self.assertFalse(run["pickup_exposed"])
        rows = run["steps"]
        self.assertEqual([r["gas_network"]["event"] for r in rows[:5]],
                         ["trip",None,"front","float","trip"])
        self.assertEqual(rows[2]["gas_network"]["branch_events"],[dict(branch=1,event="fill")])
        self.assertGreater(rows[3]["branches"][0]["gas_m3"],0)
        self.assertAlmostEqual(rows[3]["port_in_m3"][0],-4e-8,17)
        self.assertEqual(rows[4]["branches"][1]["share"],0)
        self.assertTrue(rows[4]["reservoirs"][0]["wet"])
        self.assertLess(rows[-1]["port_in_m3"][0],0.)
        self.assertGreater(rows[0]["branches"][0]["share"],2/3)
        for r in rows:
            self.assertAlmostEqual(r["thermal_error_J"],0.,8)
            self.assertAlmostEqual(r["mechanical_error_J"],0.,10)
            self.assertAlmostEqual(r["loss_error_J"],0.,12)
            self.assertAlmostEqual(r["gas_network"]["inventory_error_J_K"],0.,14)
            for b in r["branches"]:
                self.assertAlmostEqual(b["imbalance_J"],0.,8)
                self.assertAlmostEqual(b["volume_error_m3"],0.,17)
            self.assertAlmostEqual(fsum(a["liquid_m3"] for a in r["reservoirs"]+r["branches"]),
                                   28e-6,17)
        with TemporaryDirectory() as d:
            args = dict(source="synthetic",revision="float")
            first = parallel_cycle.stream(d+"/r",job,**args,budget=3)
            self.assertTrue(first["pickup_exposed"])
            tail = parallel_cycle.stream(d+"/r",job,**args,resume=True)
            self.assertEqual(first["steps"]+tail["steps"],rows)

    def test_empty_seats(self):
        job = vented()
        cfg = job["manifold"]
        cfg["reservoirs"].reverse()
        for a in cfg["reservoirs"]:
            a.update(capacity_m3=.001)
            for key in ("wall_K","gas_wall_W_K","wall_capacity_J_K"):
                a.pop(key,None)
        cfg["commands"][0].update(pump_Pa=[-80000,50000])
        cfg["commands"][1].update(pump_Pa=[80000,-50000])
        rows = parallel_cycle.solve(**job)["steps"]
        self.assertEqual([r["gas_network"]["branch_events"][0]["branch"] for r in rows[1:3]],[0,1])
        self.assertEqual(rows[3]["port_in_m3"],[0.,0.])
        self.assertTrue(all(b["liquid_m3"]==0 for b in rows[3]["branches"]))
        self.assertTrue(any(r["reservoirs"][1]["wet"] for r in rows[4:]))
        for row in rows:
            # Independent adiabatic piston work, including each connected gas void.
            work = 0.
            connected = row["gas_network"]["connected_ends"]
            for i,a in enumerate(row["reservoirs"]):
                v = .001-a["liquid_m3"]
                if i in connected:
                    v += fsum(b["gas_m3"] for b in row["branches"])
                p = 1e5*(.00099/v)**1.4
                self.assertAlmostEqual(a["gas_Pa"],p,5)
                work += (p*v-99.)/.4
            self.assertAlmostEqual(work,fsum(r["gas_and_walls_J"] for r in rows
                                              if r["time_s"]<=row["time_s"]),9)
            self.assertAlmostEqual(row["thermal_error_J"],0.,8)
            self.assertAlmostEqual(row["mechanical_error_J"],0.,10)
