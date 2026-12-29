import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve


class Settlement(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).resolve().parents[1]/"examples/extension.json").read_text())

    def test_series(self):
        for order in (1,2):
            for n in (1,2):
                for part in self.case["parts"].values():
                    part["shape"] = [n,n,n]
                r = solve(dict(self.case, order=order))
                self.assertAlmostEqual(r["anchors"]["pull"]["reaction_N"][0],10)
                self.assertEqual(r["anchors"]["pull"]["reaction_N"][1:], [None,None])
                fields = solve(r["case"])
                np.testing.assert_allclose(np.array(fields["stress_Pa"])[:,0],1e5)
                self.assertLess(fields["residual_N"],1e-10)
                # Same free thermal extension cancels the imposed stretch.
                # Use matching expansion on the bond and lateral symmetry
                # planes so neither the clamp nor mismatch causes stress.
                materials = [dict(m, alpha_per_K=7.5e-6) for m in r["case"]["materials"]]
                fixed = [3*i+j for i,x in enumerate(r["case"]["nodes_m"])
                         for j,coord in enumerate(x) if coord == 0]
                hot = solve(dict(r["case"], fixed=fixed, materials=materials,
                                 delta_K=[10]*len(fields["displacement_m"])))
                np.testing.assert_allclose(hot["stress_Pa"],0,atol=1e-6)

    def test_rotation(self):
        case = solve(self.case)["case"]
        case["fixed"] = []
        x = np.array(case["nodes_m"])
        u = np.cross([1e-5,2e-5,-3e-5],x)
        case["prescribed_m"] = list(enumerate(u.ravel().tolist()))
        result = solve(case)
        np.testing.assert_allclose(result["stress_Pa"],0,atol=1e-7)
        np.testing.assert_allclose(result["mid_displacement_m"],u[result["mid_edges"]].mean(axis=1))

    def test_conflict(self):
        self.case["anchors"]["probe"]["fixed_axes"] = [0]
        with self.assertRaisesRegex(ValueError,"conflicting"):
            solve(self.case)
