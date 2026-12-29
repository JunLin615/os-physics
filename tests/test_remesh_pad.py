import unittest

import numpy as np

from benchmarks.remesh_pad import case
from os_physics import solve


class Remesh(unittest.TestCase):
    def test_affine_reintegration(self):
        data = case()
        mapped = solve(data)
        spec = data["additional_sources"]["ramp"].pop("integrated_surface")
        spec.pop("nodal_power_W")
        spec.update(inward_W_m2=-1e4, gradient_W_m3=[0, 2e6, 0], origin_m=[0]*3)
        data["additional_sources"]["ramp"]["surface_flux"] = spec
        direct = solve(data)
        for key in ("applied_power_W", "temperature_K", "flux_W_m2"):
            np.testing.assert_allclose(mapped[key], direct[key], atol=1e-10)
        self.assertAlmostEqual(sum(mapped["sink_W"]), 0.)
        self.assertGreater(np.ptp(mapped["temperature_K"]), 1.)

    def test_partial(self):
        data = case(.005)
        out = solve(data)
        # Integrate 2e7*y over y=5..10 mm, z=0..10 mm.
        reaction = out["structure"]["reaction_N"]
        x = data["structure"]["nodes_m"]
        np.testing.assert_allclose(np.sum(reaction, axis=0), [-7.5, 0, 0], atol=1e-10)
        np.testing.assert_allclose(np.cross(x, reaction).sum(axis=0),
                                   [0, -.0375, 7/120], atol=1e-11)
        self.assertAlmostEqual(sum(out["sink_W"]), .25)
        self.assertAlmostEqual(data["metadata"]["coverage"]["uncovered_W"], -.25)
        self.assertAlmostEqual(out["balance_W"], 0.)
        data.update(times_s=[0., .1, .3], initial_K=[300.]*8, capacity_J_m3K=[1e6])
        data["additional_sources"]["ramp"]["power_scale"] = [1., 0.]
        history = solve(data)["intervals"]
        self.assertAlmostEqual(history[0]["input_J"], .025)
        self.assertAlmostEqual(history[1]["input_J"], 0.)

    def test_bad_load(self):
        data = case()
        spec = data["additional_sources"]["ramp"]["integrated_surface"]
        for power in ([0]*7, [1]*8, [0, np.nan]*4):
            spec["nodal_power_W"] = power
            with self.assertRaises(ValueError):
                solve(data)
