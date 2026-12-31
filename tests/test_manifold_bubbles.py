"""Synthetic stirred suspension and screened pickup in a cooling circuit."""
import json
from math import exp, fsum
from tempfile import TemporaryDirectory
import unittest

from os_physics import parallel_cycle
from test_manifold_lanes import lanes


def bubbles():
    case = lanes()
    case["manifold"]["slugs"]["same_port"][0]["bubbles"] = dict(
        rise_m_s=.02, initial_kg=[0.,0.])
    return case


class Bubbles(unittest.TestCase):
    def test_still(self):
        case = bubbles()
        cfg = case["manifold"]
        cfg["commands"] = [dict(duration_s=.6,pump_Pa=[0.,0.],conductance_fraction=[0.,0.])]
        cfg["slugs"]["same_port"][0]["bubbles"]["initial_kg"] = [1e-8, 0.]
        tank = cfg["reservoirs"][0]
        # Two successive, different residence times. No entrainment.
        a = tank["area_m2"]*.02/4e-6
        b = tank["area_m2"]*.02/6e-6
        lo = 1e-8*exp(-a*.6)
        hi = 1e-8*a*(exp(-a*.6)-exp(-b*.6))/(b-a)
        rows = parallel_cycle.solve(**case)["steps"]
        out = rows[-1]["gas_network"]["bubbles"][0]
        self.assertAlmostEqual(out["layer_kg"][0],lo,19)
        self.assertAlmostEqual(out["layer_kg"][1],hi,19)
        self.assertAlmostEqual(fsum(r["gas_network"]["bubbles"][0]["surface_kg"]
                                    for r in rows),1e-8-lo-hi,19)

    def test_spray(self):
        case = bubbles()
        opts = dict(source="synthetic",revision="a")
        with TemporaryDirectory() as tmp:
            first = parallel_cycle.stream(tmp+"/log",case,**opts,budget=3)
            last = parallel_cycle.stream(tmp+"/log",case,**opts,resume=True)
        rows = json.loads(json.dumps(parallel_cycle.solve(**case), allow_nan=False))["steps"]
        self.assertEqual(first["steps"]+last["steps"],rows)
        gas = rows[2]["gas_network"]
        self.assertGreater(gas["plume_gas_impulse_N_s"][0],0.)
        self.assertGreater(gas["bubbles"][0]["layer_kg"][0],0.)
        self.assertGreater(rows[-1]["gas_network"]["bubbles"][0]["screen_kg"],0.)
        total = 0.
        for r in rows:
            g = r["gas_network"]
            a = g["bubbles"][0]
            total += g["air_recirculated_kg"][0]-a["screen_kg"]-a["surface_kg"]
            self.assertAlmostEqual(total,fsum(a["layer_kg"]),19)
            self.assertAlmostEqual(g["plume_gas_impulse_N_s"][0]+g["plume_liquid_impulse_N_s"][0],
                                   g["jet_impulse_N_s"][0],15)
            self.assertAlmostEqual(a["energy_error_J"],0.,16)
            self.assertAlmostEqual(r["system_error_J"],0.,9)

    def test_invalid(self):
        for kw in [dict(rise_m_s=-1.),dict(initial_kg=[1.,1.])]:
            case = bubbles()
            case["manifold"]["slugs"]["same_port"][0]["bubbles"].update(kw)
            with self.assertRaisesRegex(ValueError,"bubbles"):
                parallel_cycle.solve(**case)
