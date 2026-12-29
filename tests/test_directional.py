import json
from pathlib import Path
import unittest

import numpy as np
from scipy.optimize import brentq

from benchmarks.conductivity import slab
from os_physics import solve


def example(name):
    return json.loads((Path(__file__).parents[1]/f"examples/{name}.json").read_text())


class Directional(unittest.TestCase):
    def test_variable_lateral_flux(self):
        out = solve(example("directional"))
        model = out["case"]["structure"]
        fields = out["fields"]
        # T=300+1000z. The lateral flux flips at z=10 mm, div(q)=0.
        z = np.array(model["nodes_m"])[:, 2]
        np.testing.assert_allclose(fields["temperature_K"], 300+1000*z, atol=1e-9, rtol=0)
        mid = z[model["tetrahedra"]].mean(axis=1)
        q = np.column_stack((-2000+200000*mid, 1000-100000*mid, np.full_like(mid, -4000)))
        np.testing.assert_allclose(fields["flux_W_m2"], q, atol=1e-6, rtol=0)
        self.assertAlmostEqual(sum(fields["sink_W"]), .4, places=10)

    def test_independent_transient_balance(self):
        m = example("assembly-pulse")
        m.update(conductivity_W_mK=[[[100,-20,0],[-20,70,0],[0,0,80]]],
                 conductivity_law=dict(reference_K=[300], slope_W_mK2=[-1], range_K=[[280,350]]),
                 fixed_K={"0":300, "2":300, "3":300}, snapshot_indices=[1,2])
        out = solve(m)
        prev = 0
        for i, load in enumerate([.75, 0]):
            # Single free x vertex. Heat capacity divided by dt equals 100*L/6.
            rise = brentq(lambda t: (100-t/4)*t + 100*(t-prev) - load*6000, 0, 50)
            self.assertAlmostEqual(out["history_K"][i+1][1], 300+rise)
            np.testing.assert_allclose(out["snapshots"][i]["flux_W_m2"][0],
                                       [-(100-rise/4)*rise*1000,20000*rise,0], atol=1e-6)
            self.assertLess(abs(out["intervals"][i]["imbalance_J"]), 1e-11)
            prev = rise

    def test_mixed_materials_and_scalar_limit(self):
        m = slab(1)
        del m["conductivity_law"]
        before = solve(m)
        m["structure"]["materials"] *= 2
        m["structure"]["material_ids"] = [0,1]*3
        m["conductivity_W_mK"] = [1, np.eye(3).tolist()]
        after = solve(m)
        for key in ("temperature_K", "flux_W_m2", "sink_W"):
            np.testing.assert_allclose(before[key], after[key], atol=1e-8)
        self.assertEqual(after["cell_conductivity_W_mK"], [np.eye(3).tolist()]*6)

    def test_reject_inconsistent_or_indefinite(self):
        m = slab(1)
        for a, reason in (([[1,1,0],[0,1,0],[0,0,1]], "symmetric"),
                          ([[1,2,0],[2,1,0],[0,0,1]], "positive definite")):
            m["conductivity_W_mK"] = [a]
            with self.assertRaisesRegex(ValueError, reason):
                solve(m)
        m["conductivity_W_mK"] = [1]
        m["conductivity_law"]["slope_W_mK2"] = [[[0,.02,0],[.02,0,0],[0,0,0]]]
        with self.assertRaisesRegex(ValueError, "positive definite"):
            solve(m)
