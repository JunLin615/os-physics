import json
from pathlib import Path
import unittest

import numpy as np
from scipy.integrate import quad_vec
from scipy.linalg import expm

from os_physics import solve


class PairHeat(unittest.TestCase):
    def setUp(self):
        self.data = json.loads((Path(__file__).parents[1]/"examples/pair_heat.json").read_text())

    def test_out_and_back(self):
        first, last = solve(self.data)["history"]
        self.assertEqual(first["work_J"], .625)
        self.assertEqual(last["work_J"], .5)
        self.assertGreater(first["probes_K"]["right_minus_left"][0], 0)
        self.assertLess(last["probes_K"]["right_minus_left"][1], 0)
        # Constant cap 1 Pa at 3/4 m/s. Slip starts at 1/6 and
        # after reversal at 1/3 of the second leg. Integrate actual
        # moving barycentrics and thermal decay, independently of bins.
        for matrix in (np.eye(4), np.eye(4)-.25*np.ones((4, 4))):
            self.data["conductance_W_K"] = matrix.tolist()
            old = np.zeros(4)
            for j, row in enumerate(solve(self.data)["history"]):
                def heat(t):
                    y = .75*(1-t if j else t)
                    return .375*np.array([1., .875-y, y, .125])
                def state(t):
                    return expm(matrix*(t-1)) @ heat(t)
                start = (1+j)/6
                old = expm(-matrix) @ old+quad_vec(state, start, 1.)[0]
                for key, value in (("end_range_K", old), ("deposited_J", quad_vec(heat, start, 1.)[0])):
                    lo, hi = np.array(row[key]).T
                    self.assertTrue(np.all((lo-1e-14 <= value) & (value <= hi+1e-14)))
                lo, hi = row["probes_K"]["right_minus_left"]
                self.assertLessEqual(lo, old[2]-old[1])
                self.assertGreaterEqual(hi, old[2]-old[1])

    def test_full_shoe(self):
        self.data.update(conductance_W_K=np.zeros((4, 4)).tolist(), shoe_share=1.)
        last = solve(self.data)["history"][-1]
        np.testing.assert_allclose(last["end_range_K"], [[1.125]*2]+[[0., 0.]]*3)

    def test_invalid(self):
        for opts in (dict(area_m2=0), dict(duration_s=[1]), dict(shoe_share=1.2),
                     dict(probes={"a":[1]}), dict(capacity_J_K=np.zeros((4, 4)).tolist())):
            with self.assertRaises(ValueError):
                solve(dict(self.data, **opts))
