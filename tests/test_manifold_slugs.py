"""Synthetic unpartitioned horizontal jackets and layered return jets."""
from math import exp, fsum
import json
from tempfile import TemporaryDirectory
import unittest

from os_physics import parallel_cycle
from test_manifold_cycle import manifold


def train():
    job = manifold()
    cfg = job["manifold"]
    cfg["reservoirs"][0].update(lower_m3=4e-6, lower_K=290., upper_K=320.,
                                expansion_per_K=.001, density_reference_K=300.,
                                overturn_m3_s=0., jet_entrainment=.35)
    cfg.update(slugs=dict(plenum=dict(volume_m3=.001, gas_Pa=100000., gas_K=300.),
                          tank_conductance_J_K_s_Pa=[1e-8, 2e-8],
                          gaps_m3=[[], [[.2e-6, .9e-6], [1.1e-6, 2.9e-6], [3.2e-6, 3.5e-6]]]),
               commands=[dict(duration_s=.15, pump_Pa=[-40000, -30000], admit_m3=[1e-6, None]),
                         dict(duration_s=.2, pump_Pa=[30000, 35000]),
                         dict(duration_s=.25, pump_Pa=[1000, -1000])])
    return job


class Slugs(unittest.TestCase):
    def test_train(self):
        job = train()
        with TemporaryDirectory() as d:
            args = dict(source="synthetic", revision="vent")
            head = parallel_cycle.stream(d+"/log", job, budget=4, **args)
            tail = parallel_cycle.stream(d+"/log", job, resume=True, **args)
        self.assertTrue(tail["complete"])
        run = json.loads(json.dumps(parallel_cycle.solve(**job), allow_nan=False))
        rows = run["steps"]
        self.assertEqual(head["steps"]+tail["steps"], rows)
        self.assertEqual(rows[0]["gas_network"]["admissions"][0]["event"], "split")
        self.assertEqual(rows[3]["branches"][0]["liquid_m3"], 0.)
        self.assertEqual(rows[-1]["slugs"]["full"], [True, True])
        self.assertEqual([e["event"] for r in rows for e in r["gas_network"]["branch_events"]],
                         ["empty"]*4+["join", "fill", "join", "fill"])
        for r in rows:
            self.assertAlmostEqual(fsum(a["liquid_m3"] for a in r["reservoirs"]+r["branches"]),
                                   25.2e-6, 17)
            for key in ("mechanical_error_J", "system_error_J", "thermal_error_J", "loss_error_J"):
                self.assertAlmostEqual(r[key], 0., 9)
            for b in r["branches"]:
                self.assertAlmostEqual(b["volume_error_m3"], 0., 17)
                self.assertAlmostEqual(b["imbalance_J"], 0., 9)
            self.assertAlmostEqual(r["gas_network"]["inventory_error_J_K"], 0., 14)
            self.assertAlmostEqual(r["gas_network"]["volume_error_m3"], 0., 17)
        # A whole stroke at rest in the isolated right slug.
        b = rows[4]["branches"][1]
        self.assertAlmostEqual(b["segments"][2]["wet_m2_s"],
                               .0007*(.3/1.5)*rows[4]["duration_s"], 15)
        self.assertLess(b["segments"][2]["liquid_K"], 295.)

    def test_jet(self):
        job = train()
        row = parallel_cycle.solve(**job, budget=1)["steps"][0]
        a = row["reservoirs"][0]
        v = row["returned_m3"][0]
        self.assertGreater(v, 0.)
        high = (6e-6*320.-row["port_in_J"][0]/4e6)/(6e-6+v)
        decay = exp(-.35*v*(1/4e-6+1/(6e-6+v)))
        self.assertAlmostEqual(a["jet_exchange_m3"], .35*v, 17)
        self.assertAlmostEqual(a["upper_K"]-a["lower_K"], (high-290.)*decay, 11)
        self.assertGreater(row["mixing_potential_J"], 0.)

    def test_symmetric(self):
        from scipy.integrate import quad
        job = manifold()
        cfg = job["manifold"]
        for a in cfg["reservoirs"]:
            for key in ("wall_K", "wall_capacity_J_K", "gas_wall_W_K"):
                a.pop(key, None)
        cfg.update(slugs=dict(plenum=dict(volume_m3=40e-6, gas_Pa=100000., gas_K=300.),
                              tank_conductance_J_K_s_Pa=[0., 0.], gaps_m3=[[[1e-6, 3e-6]], []]),
                   commands=[dict(duration_s=.6, pump_Pa=[20000., 20000.])])
        first = parallel_cycle.solve(**job)["steps"][0]
        # Adiabatic tanks each supply x. The plenum compresses by 2x.
        def inverse(x):
            head = 1e5*(40e-6/(40e-6+x))**1.4 + 2e4-1e8*x
            gas = 1e5*(42e-6/(42e-6-2*x))**1.4
            return .75e9/(head-gas)
        self.assertAlmostEqual(first["time_s"], quad(inverse, 0., 1e-6)[0], 11)
        self.assertEqual(first["gas_network"]["branch_events"], [dict(branch=0, event="fill")])
        self.assertAlmostEqual(first["pump_work_J"], .04, 12)

        cfg["slugs"]["gaps_m3"][0] = [[0., 1e-6], [3e-6, 4e-6]]
        row = parallel_cycle.solve(**job)["steps"][0]
        self.assertAlmostEqual(row["time_s"], first["time_s"], 11)
        self.assertEqual(row["branches"][0]["gaps_m3"], [])
        self.assertEqual([e["event"] for e in row["gas_network"]["branch_events"]],
                         ["join", "fill"])

    def test_attached_split(self):
        job = train()
        job["manifold"]["commands"][0]["admit_m3"][1] = .1e-6
        rows = parallel_cycle.solve(**job)["steps"]
        self.assertEqual(len(rows[0]["branches"][1]["gaps_m3"]), 4)
        self.assertTrue(rows[-1]["slugs"]["full"][1])
        self.assertLess(max(abs(r["system_error_J"]) for r in rows), 1e-9)

    def test_invalid(self):
        job = train()
        job["manifold"]["commands"][0]["pump_Pa"] = [40000, 40000]
        with self.assertRaisesRegex(ValueError, "opening"):
            parallel_cycle.solve(**job)
        job["manifold"]["slugs"]["gaps_m3"][1][0][1] = 1.2e-6
        with self.assertRaisesRegex(ValueError, "separated"):
            parallel_cycle.solve(**job)

    def test_float_vent(self):
        job = float_vent()
        rows = parallel_cycle.solve(**job)["steps"]
        self.assertEqual(rows[0]["gas_network"]["switched_pickups"], [0])
        self.assertEqual(rows[1]["gas_network"]["admissions"][0]["event"], "split")
        self.assertEqual(rows[2]["gas_network"]["branch_events"], [dict(branch=0, event="fill")])
        self.assertEqual(rows[3]["gas_network"]["switched_pickups"], [0])
        for i,r in enumerate(rows):
            gas = r["gas_network"]
            if 1 <= i <= 3:
                self.assertEqual(r["withdrawn_m3"][0], 0.)
                self.assertGreater(gas["vent_enthalpy_in_J"][0], 0.)
            else:
                self.assertEqual(gas["vent_enthalpy_in_J"][0], 0.)
            self.assertAlmostEqual(r["system_error_J"], 0., 9)


def float_vent():
    job = manifold()
    cfg = job["manifold"]
    cfg["reservoirs"][0].update(expose_m3=9.9e-6, immerse_m3=9.98e-6)
    cfg.update(slugs=dict(plenum=dict(volume_m3=.001, gas_Pa=105000., gas_K=300.),
                          tank_conductance_J_K_s_Pa=[0., 0.], gaps_m3=[[], []],
                          exposure_taps_m3=[.15e-6, None], float_conductance_J_K_s_Pa=[2e-7, 0.]),
               commands=[dict(duration_s=.01, pump_Pa=[12000, -3000]),
                         dict(duration_s=.59, pump_Pa=[15000, 15000])])
    return job
