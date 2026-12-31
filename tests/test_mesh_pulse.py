import unittest
import numpy as np
from os_physics import examples, solve, solid_pulse


class MeshPulse(unittest.TestCase):
    def test_rebuild(self):
        j = examples.load("mesh_pulse")
        r = solve(j)
        first, last = r["edits"]["history"]
        self.assertEqual(first["fields"]["body"]["alloy"]["temperature_K"],
                         j["history"]["initial_K"]["body"])
        step = last["interval"]
        self.assertAlmostEqual(step["bath_out_J"], 3-r["edits"]["totals"]["removed_J"]
                               -r["edits"]["totals"]["after_J"])
        self.assertGreater(step["bath_out_J"], 0)
        self.assertAlmostEqual(step["imbalance_J"], 0)
        self.assertEqual(r["response"], solid_pulse.solve(**r["pulse"]))
        self.assertAlmostEqual(r["gauges"]["end"]["area_m2"], 1e-4)
        self.assertAlmostEqual(sum(r["pulse"]["thermal"]["bath_W_K"]), .01)
        for role in ("gauge","load","bath"):
            j = examples.load("mesh_pulse")
            del j["history"]["layers"][1]["offsets_m"][role]
            with self.assertRaises(ValueError):
                solve(j)

    def test_equilibrium(self):
        j = examples.load("mesh_pulse")
        h = j["history"]
        h["layers"] = h["layers"][:1]
        h.update(baths={}, power_W={}, initial_K=dict(body=310.))
        j["segments"] = [dict(dt_s=1e-6)]
        r = solve(j)
        step = r["response"]["steps"][0]
        np.testing.assert_allclose(step["relative_m"], r["equilibrium"]["displacement_m"], atol=1e-18)
        np.testing.assert_allclose(step["velocity_m_s"], 0, atol=1e-13)
        # Compressive end load reduces the first bending frequency.
        cold = solve(dict(j, geometric_stiffness=False))
        self.assertLess(step["frequency_Hz"][0], cold["response"]["steps"][0]["frequency_Hz"][0])
