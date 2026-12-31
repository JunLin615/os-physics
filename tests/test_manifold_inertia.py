"""Synthetic inclined liquid plugs between pneumatic chambers."""
import json
from tempfile import TemporaryDirectory
import unittest

from os_physics import parallel_cycle
from test_manifold_slugs import train


def inclined():
    job = train()
    cfg = job["manifold"]
    gaps = [[.3e-6,1.3e-6],[2.3e-6,3.5e-6]]
    vent = dict(dead_m3=.001, gas_Pa=100000., gas_K=300., conductance_J_K_s_Pa=1e-7)
    spec = dict(area_m2=1e-5, rise_m=.01, drag_per_s=2., density_kg_m3=1000.,
                velocity_m_s=[.04], vents=[vent.copy() for _ in gaps])
    cfg["slugs"].update(gaps_m3=[gaps,[]],motion=[spec,None])
    cfg["commands"] = [dict(duration_s=.6,pump_Pa=[0.,0.],conductance_fraction=[0.,0.])]
    return job


def collision():
    job = inclined()
    cfg = job["manifold"]
    group = cfg["slugs"]
    group["gaps_m3"][0] = [[.3e-6,1.3e-6],[2.3e-6,2.5e-6],[3.e-6,3.5e-6]]
    spec = group["motion"][0]
    spec["vents"].append(spec["vents"][0].copy())
    spec.update(velocity_m_s=[.9,-.3],rise_m=0.,drag_per_s=0.)
    cfg["loss_to_liner"] = [[0.]*6,[.4,0.,0.,0.,0.,0.],[0.]*6]
    return job


class Motion(unittest.TestCase):
    def check_ledgers(self, rows):
        for row in rows:
            for key in ("mechanical_error_J", "system_error_J", "thermal_error_J", "loss_error_J"):
                self.assertAlmostEqual(row[key], 0., 9)
            self.assertAlmostEqual(row["gas_network"]["volume_error_m3"], 0., 16)
            self.assertAlmostEqual(row["branches"][0]["volume_error_m3"], 0., 16)
            self.assertAlmostEqual(row["gas_network"]["inventory_error_J_K"], 0., 13)
            for residual in row["gas_network"]["impulse_error_N_s"]:
                self.assertAlmostEqual(residual, 0., 12)

    def test_slope(self):
        from scipy.integrate import solve_ivp
        job = inclined()
        for vent in job["manifold"]["slugs"]["motion"][0]["vents"]:
            vent["conductance_J_K_s_Pa"] = 0.
        rows = parallel_cycle.solve(**job)["steps"]
        # Independent polytropic chambers and axial acceleration in SI units.
        def reference(_, y):
            x, v = y
            left = 1e5*(.001001/(.001001+1e-5*x))**1.4
            right = 1e5*(.0010012/(.0010012-1e-5*x))**1.4
            return v, (left-right)*.01-9.80665*.025-2*v
        sol = solve_ivp(reference,(0.,.6),[0.,.04],method="DOP853",atol=1e-13,rtol=1e-12,
                        events=lambda _,y:y[1])
        self.assertAlmostEqual(rows[0]["time_s"], sol.t_events[0][0], 9)
        self.assertAlmostEqual(rows[-1]["slugs"]["islands"][0][0][0], 1.3e-6+1e-5*sol.y[0,-1], 15)
        self.check_ledgers(rows)

    def test_merge(self):
        job = collision()
        with TemporaryDirectory() as d:
            args = dict(source="synthetic",revision="dynamic")
            head = parallel_cycle.stream(d+"/log",job,budget=1,**args)
            tail = parallel_cycle.stream(d+"/log",job,resume=True,**args)
        rows = json.loads(json.dumps(parallel_cycle.solve(**job),allow_nan=False))["steps"]
        self.assertEqual(head["steps"]+tail["steps"], rows)
        self.check_ledgers(rows)
        r = rows[0]
        gas = r["gas_network"]
        a,b = [q/1.e-5 for q in gas["preimpact_flow_m3_s"]]
        self.assertEqual(gas["branch_events"][0]["event"],"merge")
        self.assertAlmostEqual(r["slugs"]["motion"][0]["velocity_m_s"][0], (2*a+b)/3, 12)
        self.assertAlmostEqual(gas["capture_J"][0], .001*(a-b)**2/6, 13)
        self.assertAlmostEqual(r["loss_to_liner_J"][0], .4*gas["capture_J"][0], 13)
        self.assertGreater(abs(gas["vent_enthalpy_in_J"][2]),0.)
        join = rows[1]["gas_network"]
        self.assertEqual(join["branch_events"][0]["event"],"join")
        self.assertAlmostEqual(join["momentum_before_capture_N_s"][0],join["impulse_to_support_N_s"][0],13)

    def test_fill(self):
        job = inclined()
        job["manifold"]["commands"] = [dict(duration_s=.6,pump_Pa=[30000.,30000.])]
        rows = parallel_cycle.solve(**job)["steps"]
        self.assertTrue(rows[-1]["slugs"]["full"][0])
        self.check_ledgers(rows)

    def test_rise(self):
        job = inclined()
        job["manifold"]["slugs"]["motion"][0]["rise_m"] = .5
        with self.assertRaisesRegex(ValueError, "rise"):
            parallel_cycle.solve(**job)
