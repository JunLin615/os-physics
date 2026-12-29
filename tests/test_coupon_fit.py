import unittest

import numpy as np
from benchmarks.coupon_fit import case
from os_physics.identify import solve


class Coupon(unittest.TestCase):
    def test_rank(self):
        result = solve(**case(single=True))
        self.assertEqual(result["rank"], 1)
        self.assertIsNone(result["std"])
        self.assertFalse(result["locally_identifiable"])

    def test_gls(self):
        req = case()
        result = solve(**req)
        self.assertEqual(result["units"], ["K","m²"])
        self.assertEqual(result["rank"], 2)
        mount, area = result["estimates"]
        self.assertAlmostEqual(mount, 94.98404, places=4)
        self.assertAlmostEqual(area*1e6, 100.20495, places=4)

        # Independently invert the dense data covariance. The force is
        # affine in area and area/L(mount), so GLS needs no iterations.
        table = req["experiments"][0]["model"]["csv_text"]
        t, e, length = np.loadtxt(table.splitlines()[1:], delimiter=",").T
        E = np.poly1d(np.polyfit(t,e,1))
        L = np.poly1d(np.polyfit(t,length,2))
        temp = np.array([83.,97.,109.,117.])
        X = np.column_stack([E(temp), -E(temp)*L(temp)])
        rows = result["training"] + result["holdout"]
        S = np.array([list(r["shared"].values()) for r in rows])
        R = S@S.T + np.eye(4)
        # Scale and center columns before solving.
        X[:,1] += X[:,0]*L(95.)
        X[:,0] *= 1e-4
        Q = np.linalg.solve(R[:3,:3],X[:3]).T
        G = np.linalg.solve(Q@X[:3], Q)
        prediction = X[3]@G
        self.assertAlmostEqual(prediction @ [r["value"] for r in rows[:3]], rows[3]["predicted"], places=4)
        contrast = np.r_[prediction, -1.]
        self.assertAlmostEqual(contrast@R@contrast, rows[3]["prediction_std"]**2, places=5)

    def test_thermometry_and_strain(self):
        req = case(single=True)
        run = req["experiments"][0]
        run["bindings"] = {"restraint/final_K/0":"bath"}
        req["initial"] = dict(bath=83.)
        run["observations"] = [dict(path="input/restraint/final_K/0", value=83.,sigma=.01),
                               dict(path="restraint/free_strain/0",value=-.00014,sigma=.00001)]
        result = solve(**req)
        self.assertEqual([r["unit"] for r in result["training"]], ["K","1"])
        self.assertAlmostEqual(result["estimates"][0],83.,places=3)
