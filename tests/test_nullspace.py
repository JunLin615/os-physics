from copy import deepcopy
import json
from pathlib import Path
import unittest

import numpy as np

from os_physics.identify import solve


class NullTests(unittest.TestCase):
    def test_sum_and_bath_contrast(self):
        case = json.loads((Path(__file__).parents[1]/"studies/support_heat.json").read_text())
        case.update(diagnose_null=True, initial=dict(left=2,right=1))
        self.assertEqual(solve(**case)["unresolved_log_projector"], [[0,0],[0,0]])
        case["experiments"][1]["holdout"] = True
        equal = deepcopy(case["experiments"][-1])
        equal["model"]["fixed_K"]["1"] = 300
        equal.update(name="power only")
        case["experiments"].append(equal)
        r = solve(**case)
        # One reading fixes only the sum. In log units this means
        # 2 dz_left + dz_right = 0 along the unresolved direction.
        projector = np.array([[1,-2],[-2,4]])/5
        np.testing.assert_allclose(r["unresolved_log_projector"], projector, atol=1e-7)
        warm, _, power = r["holdout"]
        gradient = np.array([-10/3,1/3]) @ projector
        np.testing.assert_allclose(warm["unresolved_log_gradient"], gradient, atol=1e-7)
        self.assertAlmostEqual(warm["unresolved_log_sensitivity"], np.linalg.norm(gradient), places=6)
        self.assertLess(power["unresolved_log_sensitivity"], 1e-7)
        self.assertIsNone(r["holdout_chi_square"])

    def test_no_thermal_excitation(self):
        case = json.loads((Path(__file__).parents[1]/"studies/support_heat.json").read_text())
        case["experiments"][0]["model"]["power_W"][0] = 0
        case["experiments"][0]["observations"][0]["value"] = 300
        case["experiments"][1]["holdout"] = True
        r = solve(**case, diagnose_null=True, rank_atol=1e-5)
        np.testing.assert_allclose(r["unresolved_log_projector"], np.eye(2))
