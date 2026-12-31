"""Synthetic vented jackets with separate gas inventories."""
import json
import unittest
from tempfile import TemporaryDirectory

from os_physics import parallel_cycle
from test_manifold_bypass import vented


def finite():
    job = vented()
    cfg = job["manifold"]
    cfg["vents"] = [dict(clearance_m3=2e-6,gas_Pa=1e5,gas_K=t,conductance_J_K_s_Pa=g)
                    for t,g in [(290.,3e-7),(310.,1e-7)]]
    for cmd,mode in zip(cfg["commands"],["drain","refill"]):
        cmd.update(vent_mode=mode)
    return job


class FiniteVents(unittest.TestCase):
    def test_separate_fronts(self):
        job = finite()
        rows = json.loads(json.dumps(parallel_cycle.solve(**job),allow_nan=False))["steps"]
        self.assertEqual([r["gas_network"]["event"] for r in rows[:5]],
                         ["trip",None,"front","float","trip"])
        self.assertEqual(rows[2]["gas_network"]["branch_events"],[dict(branch=1,event="fill")])
        self.assertEqual(rows[4]["gas_network"]["branch_events"],[dict(branch=0,event="fill")])
        self.assertTrue(rows[4]["reservoirs"][0]["wet"])
        left,right = [b["vent"] for b in rows[1]["branches"]]
        self.assertGreater(right["gas_K"]-left["gas_K"],15.)
        self.assertGreater(left["gas_Pa"]-right["gas_Pa"],40.)
        for i,row in enumerate(rows):
            gas = row["gas_network"]
            self.assertAlmostEqual(gas["inventory_error_J_K"],0.,14)
            self.assertAlmostEqual(gas["energy_error_J"],0.,12)
            self.assertAlmostEqual(row["mechanical_error_J"],0.,10)
            self.assertAlmostEqual(row["loss_error_J"],0.,12)
            self.assertAlmostEqual(row["thermal_error_J"],0.,8)
            self.assertAlmostEqual(sum(a["liquid_m3"] for a in row["reservoirs"]+row["branches"]),28e-6,17)
            if "vent_mode" in gas:
                for j,h in enumerate(gas["vent_enthalpy_in_J"]):
                    self.assertGreater(h if i==1 else -h,0.)
                    self.assertAlmostEqual(h+gas["piston_work_in_J"][2+j],gas["stored_J"][2+j],12)
        with TemporaryDirectory() as d:
            args = dict(source="synthetic",revision="vents")
            part = parallel_cycle.stream(d+"/r",job,**args,budget=3)
            tail = parallel_cycle.stream(d+"/r",job,**args,resume=True)
            self.assertEqual(part["steps"]+tail["steps"],rows)

    def test_isolated_donor(self):
        # One rigid plenum discharges into a lower-pressure tank. At fixed V
        # the adiabatic donor has p/p0=(n/n0)^gamma regardless of throttle law.
        from os_physics._manifold_vents import stroke
        cfg = finite()["manifold"]
        tanks,vents = cfg["reservoirs"], cfg["vents"][:1]
        tanks[1]["gas_Pa"] = 98000.
        stroke(tanks,vents,1,[0.,0.],[0.],0.,1.4,.01,[0.],[1e-6],"hold")
        v = vents[0]
        self.assertLess(v["gas_Pa"],100000.)
        ratio = v["gas_Pa"]/100000.
        self.assertAlmostEqual(ratio,(ratio*290./v["gas_K"])**1.4,11)

    def test_reject_missing_mode(self):
        job = finite()
        del job["manifold"]["commands"][1]["vent_mode"]
        with self.assertRaisesRegex(ValueError,"drain"):
            parallel_cycle.solve(**job)
