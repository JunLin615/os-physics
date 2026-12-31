"""Synthetic pressure-fed return via exposed pickup."""
import unittest

from os_physics import parallel_cycle
from test_manifold_slugs import float_vent


def nozzle():
    job = float_vent()
    cfg = job["manifold"]
    cfg["reservoirs"][0].update(lower_m3=4e-6, lower_K=290.,upper_K=320.,
                                expansion_per_K=.001,density_reference_K=300.,
                                overturn_m3_s=0.,jet_entrainment=.25)
    cfg["slugs"]["same_port"] = [dict(area_m2=2e-6,density_kg_m3=1000.,
                                      seal_flow_m3_s=1e-5),None]
    return job


class Jets(unittest.TestCase):
    def test_reprime(self):
        job = nozzle()
        rows = parallel_cycle.solve(**job)["steps"]
        for row in rows:
            gas = row["gas_network"]
            if gas["isolated_pickups"] == [0]:
                v = row["returned_m3"][0]
                self.assertEqual(gas["same_port_returns"], [0])
                self.assertEqual(row["withdrawn_m3"][0],0.)
                self.assertAlmostEqual(gas["tank_conductance_J_K_s_Pa"][0],
                                       2e-7*(1-v/row["duration_s"]/1e-5),16)
                self.assertAlmostEqual(row["reservoirs"][0]["jet_exchange_m3"],.25*v,17)
                self.assertGreater(gas["jet_heat_J"][0],0.)
            for key in ("loss_error_J","mechanical_error_J","system_error_J","thermal_error_J"):
                self.assertAlmostEqual(row[key], 0., 9)
        self.assertEqual(rows[3]["gas_network"]["switched_pickups"],[0])
        self.assertTrue(rows[-1]["reservoirs"][0]["wet"])

    def test_integrate(self):
        from math import sqrt
        from scipy.integrate import quad
        job = float_vent()
        cfg = job["manifold"]
        cfg["slugs"] = dict(plenum=cfg["slugs"]["plenum"],gaps_m3=[[],[]],
                            tank_conductance_J_K_s_Pa=[0.,0.],
                            same_port=nozzle()["manifold"]["slugs"]["same_port"])
        for a in cfg["reservoirs"]:
            for key in ("wall_K","wall_capacity_J_K","gas_wall_W_K"):
                a.pop(key,None)
        for cmd in cfg["commands"]:
            cmd.update(conductance_fraction=[1.,0.])
        cfg["commands"][0]["duration_s"] = .02
        cfg["commands"][1]["duration_s"] = .58
        row = parallel_cycle.solve(**job)["steps"][2]
        # One through leg. Reconstruct the pressure difference directly from
        # the original gas states and integrate over liquid volume instead of time.
        def rate(x):
            d = 1e-7-x
            head = 15000.+2e8*d+1e5*((4e-5/(4e-5-d))**1.4-(4e-5/(4e-5+d))**1.4)
            return (sqrt(1.5e9**2+4*1.25e14*head)-1.5e9)/2.5e14
        def integral(fn):
            return quad(fn,0.,8e-8)[0]
        self.assertAlmostEqual(row["duration_s"],integral(lambda x:1/rate(x)),11)
        gas = row["gas_network"]
        self.assertAlmostEqual(gas["jet_heat_J"][0],integral(lambda x:1.25e14*rate(x)**2),12)
        self.assertAlmostEqual(gas["jet_impulse_N_s"][0],integral(lambda x:5e8*rate(x)),12)

    def test_bad_port(self):
        job = nozzle()
        job["manifold"]["slugs"]["same_port"][0]["area_m2"] = 0.
        with self.assertRaisesRegex(ValueError,"same_port"):
            parallel_cycle.solve(**job)
