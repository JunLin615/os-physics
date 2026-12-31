"""Synthetic coaxial header, opposed liquid streams and a plunging return."""
import unittest

from os_physics import parallel_cycle
from test_manifold_nozzles import nozzle


def lanes():
    job = nozzle()
    cfg = job["manifold"]
    cfg["reservoirs"][0].pop("jet_entrainment")
    cfg["commands"][0]["duration_s"] = .02
    cfg["commands"][1]["duration_s"] = .58
    del cfg["slugs"]["exposure_taps_m3"]
    cfg["slugs"]["same_port"][0].update(lane_fraction=[.5,.5],mix_area_m2=8e-6,
                                         gas_R_J_kgK=287.,air_ratio=.2)
    return job


def opposed():
    job = lanes()
    cfg = job["manifold"]
    cfg["commands"] = [dict(duration_s=.6,pump_Pa=[0.,0.])]
    cfg["slugs"]["gaps_m3"] = [[[1e-6,3e-6]]]*2
    cfg["slugs"]["motion"] = [
        dict(area_m2=1e-5,rise_m=0.,density_kg_m3=1000.,drag_per_s=0.,
             velocity_m_s=[],vents=[dict(dead_m3=.001,gas_Pa=p,gas_K=300.,
                                        conductance_J_K_s_Pa=0.)]) for p in (90000.,110000.)]
    job["max_step_s"] = .001
    return job


class Plumes(unittest.TestCase):
    def check(self, row):
        g = row["gas_network"]
        self.assertAlmostEqual(g["lane_return_m3"][0],row["returned_m3"][0],17)
        self.assertAlmostEqual(g["lane_withdrawal_m3"][0],row["withdrawn_m3"][0],17)
        self.assertAlmostEqual(g["plume_impulse_error_N_s"][0],0.,15)
        for key in ("mechanical_error_J","loss_error_J","system_error_J","thermal_error_J"):
            self.assertAlmostEqual(row[key],0.,9)

    def test_opposed(self):
        row = parallel_cycle.solve(**opposed(),budget=1)["steps"][0]
        self.check(row)
        g = row["gas_network"]
        self.assertGreater(g["suction_loss_J"][0],0.)
        self.assertGreater(g["jet_heat_J"][0],0.)
        self.assertEqual(g["air_recirculated_m3"][0],0.)
        # Fourfold spreading at conserved momentum doubles volume flow.
        self.assertAlmostEqual(row["reservoirs"][0]["jet_exchange_m3"],row["returned_m3"][0],17)

    def test_fall(self):
        job = lanes()
        rows = parallel_cycle.solve(**job,budget=3)["steps"]
        for row in rows:
            self.check(row)
        tank = job["manifold"]["reservoirs"][0]
        g = rows[2]["gas_network"]
        self.assertEqual(g["switched_pickups"],[0])
        self.assertGreater(g["jet_impulse_N_s"][0],g["nozzle_impulse_N_s"][0])
        self.assertGreater(g["air_recirculated_kg"][0],0.)
        # Work to the lip from a rising pool, integrated over its swept volume.
        h = (tank["immerse_m3"]-tank["expose_m3"])/tank["area_m2"]
        self.assertAlmostEqual(g["fall_work_J"][0],.5*1000*9.80665*h*h*tank["area_m2"],14)

    def test_invalid(self):
        job = lanes()
        job["manifold"]["slugs"]["same_port"][0]["lane_fraction"] = [.4,.5]
        with self.assertRaisesRegex(ValueError,"lane"):
            parallel_cycle.solve(**job)
