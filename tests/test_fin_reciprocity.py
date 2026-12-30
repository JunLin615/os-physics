import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve


def check(matrix, noise=.02):
    def sample(z):
        return [float(z.real),float(z.imag),float(noise*abs(z))]
    pairs = [(0,1),(1,2),(2,0)]
    return solve(dict(kind="fin_reciprocity",
                      forward=[sample(matrix[i,j]) for i,j in pairs],
                      reverse=[sample(matrix[j,i]) for i,j in pairs]))


class Reciprocal(unittest.TestCase):
    def test_three_nodes(self):
        # mW/K and mW. Include each node's 1 mW/K link to ambient.
        k = 4*np.eye(3)-np.ones((3,3))
        m = np.diag([1,2,3])@np.linalg.solve(k,np.diag([1,2,4]))
        self.assertEqual(check(m)["status"],"not_excluded")
        m[0,1] *= 1.4
        direct = check(m)
        case = json.loads((Path(__file__).parents[1]/"examples/fin_reciprocity.json").read_text())
        r = solve(case)
        self.assertEqual(direct["status"],"excluded")
        np.testing.assert_allclose(r["magnitude"],direct["magnitude"])
        np.testing.assert_allclose(r["magnitude"],1.4*(np.array([.98/1.02,1.02/.98])**3))

    def test_loaded_gates(self):
        case = json.loads((Path(__file__).parents[1]/"examples/fin_drive.json").read_text())
        case["probes"].append(dict(case["probes"][1],span_m=[.009,.012]))
        case["windows_s"] = [[10,12]]
        m = np.zeros((3,3))
        for j,watts in enumerate([.001,.002,.004]):
            case["bead_power_W"] = [[watts if i==j else 0.] for i in range(3)]
            m[:,j] = solve(case)["windows"][0]["mean_K"]
        m = np.diag([1.,2.,3.])@m
        self.assertEqual(check(m,1e-9)["status"],"not_excluded")
        m[1,2] *= .8
        self.assertTrue(check(m)["magnitude_excludes"])

    def test_phase(self):
        k = 4*np.eye(3)-np.ones((3,3))+1j*np.diag([1.,2.,3.])
        m = np.diag([1j,-2,3j])@np.linalg.solve(k,np.diag([2j,1j,-3]))
        self.assertEqual(check(m)["status"],"not_excluded")
        m[0,1] *= np.exp(.2j)
        r = check(m)
        self.assertFalse(r["magnitude_excludes"])
        self.assertTrue(r["phase_excludes"])

    def test_near_zero(self):
        m = np.ones((3,3))
        m[0,1] = 0.
        self.assertEqual(check(m)["status"],"unresolved_zero")

    def test_large_scale_and_sign(self):
        case = dict(kind="fin_reciprocity",forward=[[1e200,0.]]*4,reverse=[[1e200,0.]]*4)
        self.assertEqual(solve(case)["magnitude"],[1.,1.])
        case["reverse"][1] = [-1e200,0.]
        self.assertTrue(solve(case)["phase_excludes"])
        case["reverse"][1] = [1e-200,0.]
        self.assertEqual(solve(case)["magnitude"],[None,None])

    def test_invalid(self):
        for bad in ([[1.,0.]]*2,[[1.,-.1]]*3,[[True,0.]]*3):
            with self.assertRaises(ValueError):
                solve(dict(kind="fin_reciprocity",forward=bad,reverse=bad))
