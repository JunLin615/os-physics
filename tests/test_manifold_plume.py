"""Independent layer centroid and exchange checks at fixed tank inventory."""
from math import exp
import unittest

from os_physics import parallel_cycle
from test_manifold_energy import recovery


def plume():
    job = recovery()
    cfg = job["manifold"]
    cfg["commands"] = [dict(duration_s=.6,pump_Pa=[0.,0.],conductance_fraction=[0.,0.])]
    cfg["reservoirs"][0].update(lower_K=316.,upper_K=300.,convective_adjustment=False,
                                overturn_m3_s=4e-6,mix_W_K=0.)
    return job


class Plume(unittest.TestCase):
    def test_exchange(self):
        def potential(a):
            return 1e4*5e-6*(.025*(1-.001*(a["lower_K"]-a["temperature_K"]))
                             +.075*(1-.001*(a["upper_K"]-a["temperature_K"])))
        job = plume()
        initial = job["manifold"]["reservoirs"][0]
        previous = initial
        for row in parallel_cycle.solve(**job)["steps"]:
            tank = row["reservoirs"][0]
            self.assertAlmostEqual(tank["lower_K"]-tank["upper_K"],16*exp(-1.6*row["time_s"]),11)
            self.assertAlmostEqual(tank["overturn_m3"],.3*4e-6,17)
            self.assertLess(row["mixing_potential_J"],0.)
            self.assertAlmostEqual(row["mixing_potential_J"],potential(tank)-potential(previous),16)
            self.assertAlmostEqual(row["reservoir_stored_J"][0],-row["mixing_potential_J"],10)
            self.assertAlmostEqual(row["thermal_error_J"],0.,8)
            self.assertAlmostEqual(row["system_error_J"],0.,8)
            previous = tank

    def test_stable(self):
        job = plume()
        tank = job["manifold"]["reservoirs"][0]
        tank.update(lower_K=300.,upper_K=316.,mix_W_K=1.)
        for row in parallel_cycle.solve(**job)["steps"]:
            self.assertEqual(row["reservoirs"][0]["overturn_m3"],0.)
            self.assertGreater(row["mixing_potential_J"],0.)
        tank.update(convective_adjustment=True)
        with self.assertRaisesRegex(ValueError,"overturn"):
            parallel_cycle.solve(**job)

    def test_cold_return(self):
        job = recovery()
        tank = job["manifold"]["reservoirs"][0]
        tank.update(lower_K=308.,upper_K=308.,convective_adjustment=False,
                    overturn_m3_s=4e-6,mix_W_K=0.)
        for line in job["lines"]:
            line.update(station_K=[280.]*3,h_W_m2K=[0.]*3)
        rows = parallel_cycle.solve(**job)["steps"]
        self.assertTrue(any(r["port_in_m3"][0]<0 and r["mixing_potential_J"]<0 for r in rows))
        for row in rows:
            self.assertAlmostEqual(row["system_error_J"],0.,8)
            self.assertAlmostEqual(row["reservoir_stored_J"][0]+row["port_in_J"][0]
                                   +row["mixing_potential_J"],0.,9)
