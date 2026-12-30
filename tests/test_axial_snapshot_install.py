import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve


class InstalledSnapshot(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/axial_snapshot.json").read_text())

    def test_pairing(self):
        data = solve(self.case)
        self.assertEqual(data["corners"], 27)
        self.assertEqual(len(data["sets"]), 1)
        self.assertGreater(data["clearance_m"][2][0], 2.49e-10)
        a, b = self.case["vertices"]
        self.case["vertices"].extend([dict(a, gap_m=b["gap_m"]), dict(b, gap_m=a["gap_m"])])
        box = solve(self.case)
        self.assertGreater(box["compression_N"][2][1], 0.)
        self.assertEqual(box["clearance_m"][2][0], 0.)

    def test_distinct_rods(self):
        case = self.case
        case.update(offset_m=[-.01, .01], area_m2=[1e-4, 2e-4], mean_error_K=1e-8)
        x = np.array(case["offset_m"])
        force = np.array([7., 15.])
        area = np.array(case["area_m2"])
        # Compute compatibility and thermodynamic transform from applied forces.
        shift = force.sum()/case["support_N_m"]
        tilt = x@force/case["torsion_Nm_rad"]
        local = force/area*(1/case["stiffness_N_m3"]+case["length_m"]/case["E_Pa"])
        true = 300+(2e-6+local+shift+tilt*x)/(case["length_m"]*case["alpha_per_K"])
        u = true*np.exp(-case["alpha_per_K"]*force/(case["capacity_J_m3K"]*area))
        case["vertices"] = [dict(mean_U_K=u.tolist(), gap_m=[2e-6]*2)]
        data = solve(case)
        self.assertEqual(data["sets"][0]["active"], [True, True])
        lo, hi = np.array(data["compression_N"]).T
        self.assertTrue(np.all((lo <= force) & (hi >= force)))
        self.assertLess((hi-lo).max(), .001)

    def test_unresolved(self):
        low = solve(dict(self.case, branch_ceiling_K=305))
        self.assertFalse(low["resolved_branch"])
        self.assertNotIn("sets", low)
        for kw in [dict(mean_error_K=-1), dict(corner_limit=26), dict(vertices=[]),
                   dict(vertices=[dict(mean_U_K=[305]*3, gap_m=[-1.]*3)])]:
            with self.assertRaises(ValueError):
                solve(dict(self.case, **kw))
