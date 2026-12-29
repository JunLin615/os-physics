import json
from pathlib import Path
from unittest import TestCase

import numpy as np
from scipy.spatial.transform import Rotation

from os_physics import solve


class Overlap(TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/overlap.json").read_text())

    def check_exchange(self, result):
        self.assertLess(abs(result["balance_W"]), 1e-12)
        np.testing.assert_allclose(result["balance_N"], 0, atol=1e-12)
        np.testing.assert_allclose(result["balance_Nm"], 0, atol=1e-12)

    def test_linear_densities(self):
        result = solve(dict(self.case, samples=True))
        self.check_exchange(result)
        self.assertAlmostEqual(sum(result["b"]["power_W"]), 1.25)
        np.testing.assert_allclose(result["b"]["moment_Nm"], [.015,-.02,0], atol=1e-13)
        np.testing.assert_allclose(np.sum(result["b"]["loads_N"], axis=0), [0,0,3])
        np.testing.assert_allclose(np.array(result["a"]["loads_N"])[:, 2], [-.75,-.75,-1.25,-.25])
        self.assertAlmostEqual(3*sum(q["weight_m2"] for q in result["samples"]), .0001)
        for q in result["samples"]:
            points = []
            for side in ("a","b"):
                mesh = self.case[side]
                ids = mesh["triangles"][q[side+"_face"]]
                points.append(q[side+"_shape"] @ np.array(mesh["nodes_m"])[ids])
            np.testing.assert_allclose(*points, atol=1e-14)

    def test_oblique_translation(self):
        R = Rotation.from_rotvec([.8,-.3,.4]).as_matrix()
        t = np.array([1.,-.2,.3])
        for side in ("a","b"):
            patch = self.case[side]
            patch["nodes_m"] = (np.array(patch["nodes_m"]) @ R.T+t).tolist()
        self.case["traction_Pa"] = (np.array(self.case["traction_Pa"]) @ R.T).tolist()
        result = solve(self.case)
        self.check_exchange(result)
        moment = R @ [.015,-.02,0.] + np.cross(t, R @ [0,0,3.])
        np.testing.assert_allclose(result["b"]["moment_Nm"], moment)
        self.assertAlmostEqual(sum(result["b"]["power_W"]), 1.25)

    def test_partial_and_touching(self):
        del self.case["contact"]
        self.case["flux_W_m2"] = [1e4]*4
        x = np.asarray(self.case["b"]["nodes_m"])
        self.case["b"]["nodes_m"] = (x+[.005,0,0]).tolist()
        with self.assertRaisesRegex(ValueError,"coverage"):
            solve(self.case)
        result = solve(dict(self.case, require_full=False))
        self.check_exchange(result)
        for side in ("a","b"):
            self.assertAlmostEqual(result[side]["uncovered_m2"], 5.e-5)
        self.assertAlmostEqual(sum(result["b"]["power_W"]), .5)
        np.testing.assert_allclose(result["a"]["uncovered_force_N"], [0.,0.,.75])
        self.assertAlmostEqual(result["a"]["uncovered_W"], .5)
        np.testing.assert_allclose(np.sum(result["b"]["loads_N"], axis=0), [0.,0.,2.25])
        self.case["b"]["nodes_m"] = (x+[.01,0,0]).tolist()
        result = solve(dict(self.case, require_full=False))
        self.assertEqual(result["area_m2"], 0.)

    def test_opposite_flux(self):
        q = solve(self.case)
        reverse = dict(self.case, a=self.case["b"], b=self.case["a"],
                       contact=dict(a_K=self.case["contact"]["b_K"],
                                    b_K=self.case["contact"]["a_K"], h_W_m2K=1000),
                       traction_Pa=None)
        r = solve(reverse)
        np.testing.assert_allclose(q["a"]["power_W"], r["b"]["power_W"])
        np.testing.assert_allclose(q["b"]["power_W"], r["a"]["power_W"])

    def test_invalid_mesh(self):
        with self.assertRaisesRegex(ValueError,"overlap within"):
            solve(dict(self.case, a=dict(self.case["a"], triangles=[[0,1,2],[1,2,3]])))
        with self.assertRaisesRegex(ValueError,"winding"):
            solve(dict(self.case, a=dict(self.case["a"], triangles=[[0,1,2],[0,3,2]])))
        with self.assertRaisesRegex(ValueError,"either"):
            solve(dict(self.case, flux_W_m2=[1.]*4))
        self.case["b"]["nodes_m"][4][2] += 1.e-7
        with self.assertRaisesRegex(ValueError,"coplanar"):
            solve(self.case)

    def test_missed_signed_flux(self):
        del self.case["contact"]
        self.case["flux_W_m2"] = [-1e4,1e4,1e4,-1e4]
        x = np.asarray(self.case["b"]["nodes_m"])
        self.case["b"]["nodes_m"] = (x+[.02,0,0]).tolist()
        result = solve(dict(self.case, require_full=False))
        self.assertAlmostEqual(result["a"]["uncovered_W"], 0.)
        self.assertAlmostEqual(result["a"]["uncovered_bound_W"], 1.)
