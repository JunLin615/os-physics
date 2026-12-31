"""Two open columns driven by a precharged vent admitted at a command."""
import unittest
from os_physics import parallel_cycle
from test_manifold_cycle import manifold


def column():
    job = manifold()
    cfg = job["manifold"]
    for tank in cfg["reservoirs"]:
        for key in ("wall_K","wall_capacity_J_K","gas_wall_W_K"):
            tank.pop(key,None)
    cfg.update(commands=[dict(duration_s=.04,pump_Pa=[0.,0.],admit_m3=[2e-6,None],
                              conductance_fraction=[1.,0.]),
                         dict(duration_s=.56,pump_Pa=[10000.,10000.],conductance_fraction=[1.,0.])],
               slugs=dict(plenum=dict(volume_m3=.001,gas_Pa=100000.,gas_K=300.),
                          tank_conductance_J_K_s_Pa=[0.,0.],gaps_m3=[[],[]],
                          motion=[dict(area_m2=1e-5,rise_m=0.,density_kg_m3=1000.,
                            velocity_m_s=[],drag_per_s=0.,vents=[],
                            attached=dict(velocity_m_s=[0.],stub_m3=.5e-6,admissions=[
                                dict(gas_Pa=103000.,gas_K=300.,conductance_J_K_s_Pa=0.,
                                     dead_m3=100e-6)])),None]))
    return job


class DynamicColumns(unittest.TestCase):
    def test_split_and_fill(self):
        from scipy.integrate import solve_ivp
        # Symmetric half-line. Integrate physical front distance measured
        # outwards from the tap, in metres, using adiabatic chambers.
        def integrate(pump, span, initial):
            def rhs(t,y):
                x,u = y
                chamber = 103000*(1+x/5.)**-1.4
                tank = 100000*(1-x/4.)**-1.4+1000*x
                return u,(chamber-tank-pump-7500*u+1000*min(u,0.)*u)/(1000*(.25-x))
            def full(t,y):
                return y[0]
            full.direction = -1
            full.terminal = True
            return solve_ivp(rhs,span,initial,method="DOP853",atol=1e-14,rtol=1e-12,
                             events=(full,lambda t,y:y[1]))
        first = integrate(0.,(0.,.04),(0.,0.))
        second = integrate(10000.,(.04,.2),first.y[:,-1])
        rows = parallel_cycle.solve(**column())["steps"]
        self.assertEqual(rows[0]["gas_network"]["admissions"][0]["event"],"split")
        self.assertAlmostEqual(rows[0]["branches"][0]["gas_m3"],2e-5*first.y[0,-1],15)
        self.assertAlmostEqual(rows[1]["time_s"],second.t_events[1][0],10)
        self.assertAlmostEqual(rows[2]["time_s"],second.t_events[0][0],10)
        self.assertAlmostEqual(rows[2]["gas_network"]["capture_J"][0],
                               .0025*second.y[1,-1]**2,11)
        self.assertTrue(rows[-1]["slugs"]["full"][0])
        for row in rows:
            for err in row["gas_network"]["column_impulse_error_N_s"]:
                self.assertAlmostEqual(err,0.,12)
            for key in ("loss_error_J","thermal_error_J","mechanical_error_J","system_error_J"):
                self.assertAlmostEqual(row[key],0.,9)

    def test_stop(self):
        job = column()
        cfg = job["manifold"]
        cfg["commands"] = [dict(duration_s=.6,pump_Pa=[0.,0.],conductance_fraction=[0.,0.])]
        cfg["slugs"]["motion"][0]["attached"]["velocity_m_s"] = [.2]
        row = parallel_cycle.solve(**job,budget=1)["steps"][0]
        # Bore plus two entrance stubs weigh five grams.
        self.assertAlmostEqual(row["gas_network"]["impulse_to_support_N_s"][0],.001,14)
        self.assertAlmostEqual(row["gas_network"]["capture_J"][0],.0001,14)
        self.assertAlmostEqual(row["system_error_J"],0.,9)
