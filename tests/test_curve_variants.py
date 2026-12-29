from copy import deepcopy
import unittest

import numpy as np

from benchmarks.curve_variants import case
from os_physics.identify import solve


def independent(req, count):
    runs = req["experiments"]
    temps = [run["model"]["restraint"]["final_K"][0] for run in runs]
    rows = [run["observations"][0] for run in runs]
    u = [r["shared"]["probe"] for r in rows]
    R = .25*np.eye(len(rows))+np.outer(u,u)
    table = runs[0]["model"]["csv_text"]
    t,e,l = np.loadtxt(table.splitlines()[1:count+1], delimiter=",").T
    E = np.polyval(np.polyfit(t,e,1),temps)
    L = np.polyval(np.polyfit(t,l,2),temps)
    # Linear in A - A/L(mount) and A/L(mount). Scale for conditioning.
    X = np.column_stack((E*1e-4, E*(1-L)))
    Q = np.linalg.solve(R[:3,:3], X[:3]).T
    C = np.linalg.inv(Q@X[:3])
    predict = X[3:]@C@Q
    contrast = np.column_stack((predict,-np.eye(3)))
    y = np.array([r["value"] for r in rows])
    a = np.array([1e-4,1.])
    return a@C@Q@y[:3], a@C@a, contrast@y, np.diag(contrast@R@contrast.T)


class Variants(unittest.TestCase):
    def test_mixture(self):
        req = case()
        req["curve_variants"]["wide"]["probability"] = .25
        req["curve_variants"]["local"]["probability"] = .75
        saved = deepcopy(req)
        result = solve(**req)
        self.assertEqual(saved, req)
        wide, local = independent(req,9), independent(req,5)
        avg = lambda i: .25*wide[i]+.75*local[i]
        var = lambda i: .25*.75*(wide[i]-local[i])**2
        self.assertAlmostEqual(result["estimates"][1], avg(0), places=11)
        self.assertAlmostEqual(result["covariance"][1][1]/(avg(1)+var(0)), 1., places=5)
        np.testing.assert_allclose([r["error"] for r in result["holdout"]], avg(2), atol=1e-5)
        np.testing.assert_allclose([r["prediction_std"]**2 for r in result["holdout"]],
                                   avg(3)+var(2), atol=1e-5)

    def test_no_leakage(self):
        req = case()
        before = solve(**req)
        req["experiments"][-1]["observations"][0]["value"] += 10
        for run in req["experiments"]:
            run["model"]["restraint"]["sources"]["extra"] = {"length_ratio":[1e-7]*9}
        after = solve(**req)
        self.assertEqual(before["estimates"], after["estimates"])
        self.assertAlmostEqual(after["holdout"][-1]["error"],before["holdout"][-1]["error"]-10)

    def test_invalid(self):
        req = case()
        req["experiments"][-1]["model"]["restraint"]["final_K"] = [101.]
        with self.assertRaisesRegex(ValueError,"local.*range"):
            solve(**req)
        for update in (dict(last=1),dict(first=-1),dict(last=9),dict(probability=.2)):
            req = case()
            req["curve_variants"]["wide"].update(update)
            with self.assertRaises(ValueError):
                solve(**req)
