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

    def test_independent_work(self):
        case = self.data
        previous = np.inf
        for n in (4, 16, 64):
            result = solve(dict(case, stroke_divisions=n))
            old = 0.
            for i, row in enumerate(result["history"]):
                alt = row["stroke_replay"]
                work = (.625, .5)[i]
                self.assertEqual(alt["work_range_J"], [work, work])
                self.assertEqual(alt["strokes"], 2)
                def response(t):
                    y = .75*(1-t if i else t)
                    return .375*np.exp(t-1)*(2*y-.875)
                old = np.exp(-1)*old+quad_vec(response, (1+i)/6, 1.)[0]
                a,b = alt["probes_K"]["right_minus_left"]
                self.assertLessEqual(a, old)
                self.assertGreaterEqual(b, old)
                if i == 0:
                    self.assertEqual(a > 0, n > 4)
                    self.assertLess(b-a, previous)
                    previous = b-a
        case["path"]["kt_Pa_m"] = .25
        first = solve(dict(case, stroke_divisions=2))["history"][0]["stroke_replay"]
        self.assertEqual(first["work_range_J"], [0., 0.])
        self.assertEqual(first["strokes"], 2)

    def test_independent_storage(self):
        self.data["path"].update(point_xyz_m=[[.125,0,0],[.125,.375,.5],[.125,0,0]],
                                 point_reference_yz_m=[0,0], kt_Pa_m=16.)
        with self.assertRaisesRegex(ValueError, "outside initial disk"):
            solve(dict(self.data, stroke_divisions=2))
        self.data["path"]["disk_storage"] = True
        first = solve(dict(self.data, stroke_divisions=4, stroke_panels=4))["history"][0]
        self.assertTrue(first["storage_changes"])
        a, b = first["stroke_replay"]["work_range_J"]
        self.assertAlmostEqual(a, .625-1/16)
        self.assertAlmostEqual(b, .625-1/16)

    def test_timed_reversal(self):
        case = dict(self.data, stroke_divisions=4)
        for matrix in (np.eye(4), np.eye(4)-.25*np.ones((4, 4))):
            case["conductance_W_K"] = matrix.tolist()
            prior = solve(case)["history"]
            current = solve(dict(case, stroke_timing=True))["history"]
            old = np.zeros(4)
            for j, row in enumerate(current):
                def rate(t):
                    y = .75*(1-t if j else t)
                    return expm(matrix*(t-1)) @ (.375*np.array([1., .875-y, y, .125]))
                old = expm(-matrix) @ old+quad_vec(rate, (1+j)/6, 1.)[0]
                low, high = np.array(row["stroke_replay"]["end_range_K"]).T
                x, y = np.array(prior[j]["stroke_replay"]["end_range_K"]).T
                self.assertTrue(np.all((x <= low) & (high <= y)))
                self.assertTrue(np.all((low <= old+1e-14) & (high >= old-1e-14)))
                self.assertLess(sum(high-low), .3*sum(y-x))
                self.assertEqual(row["over_capacity"], prior[j]["over_capacity"])
        with self.assertRaises(ValueError):
            solve(dict(self.data, stroke_timing=True))
