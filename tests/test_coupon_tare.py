import unittest

import numpy as np

from benchmarks.coupon_tare import case
from os_physics import solve
from os_physics.identify import solve as identify


def gls(req):
    """Linear in inverse mounting length, offset and temperature slope."""
    table = req["experiments"][0]["model"]["csv_text"]
    t, e, length = np.loadtxt(table.splitlines()[1:], delimiter=",").T
    modulus = np.poly1d(np.polyfit(t,e,1))
    size = np.poly1d(np.polyfit(t,length,2))
    X, y, rows = [], [], []
    for run in req["experiments"]:
        model = run["model"]["restraint"]
        temp = model["final_K"][0]
        ae = model["area_m2"][0]*modulus(temp)
        for row in run["observations"]:
            loaded = "indicated" in row["path"]
            X.append([-ae*size(temp)*1e-5 if loaded else 0., 1., model["tare"]["sensor_K"][0]-95.])
            y.append(row["value"]-(ae*(1-size(temp)) if loaded else 0.))
            rows.append(row)
    X = np.array(X)
    S = np.array([[r.get("shared",{}).get(k,0) for k in rows[0]["shared"]] for r in rows])
    R = np.diag([r["sigma"]**2 for r in rows]) + S@S.T
    Q = np.linalg.solve(R[:-1,:-1], X[:-1]).T
    cov = np.linalg.inv(Q@X[:-1])
    weights = cov@Q
    params = weights@y[:-1]
    error = np.r_[X[-1]@weights,-1.]
    return params, cov, error@y, np.sqrt(error@R@error)


class Tare(unittest.TestCase):
    def test_extrapolation(self):
        for split in (False, True):
            req = case(split)
            params, cov, error, std = gls(req)
            result = identify(**req)
            self.assertEqual(result["units"], ["K","N","N/K"])
            self.assertEqual(result["rank"], 3)
            np.testing.assert_allclose(result["estimates"][1:], params[1:], atol=1e-5)
            np.testing.assert_allclose(result["std"][1:], np.sqrt(cov.diagonal()[1:]), rtol=1e-5)
            self.assertAlmostEqual(result["holdout"][0]["error"], error, places=4)
            self.assertAlmostEqual(result["holdout"][0]["prediction_std"], std, places=4)

    def test_no_reference(self):
        req = case()
        for run in req["experiments"]:
            run["observations"] = run["observations"][:1]
        params = gls(req)[0]
        # The unconstrained interpolation would need a length below
        # the fitted curve at every mounting temperature in the table.
        self.assertAlmostEqual(1/(1+1e-5*params[0]), .99571847, places=7)
        with self.assertRaisesRegex(ValueError, "table range"):
            identify(**req)

    def test_physical_reaction(self):
        model = case()["experiments"][0]["model"]
        model["restraint"].update(force_gain=2.)
        model["restraint"]["tare"].update(zero_N=-3., drift_N_K=.4)
        result = solve(model)["restraint"]
        self.assertEqual(result["unloaded_N"], [-5.])
        self.assertAlmostEqual(result["indicated_N"][0], 2*result["reaction_N"][0]-5.)
        for update in (dict(sensor_K=[]),dict(datum_K=0),dict(zero_N=True),dict(drift_N_K=None)):
            model = case()["experiments"][0]["model"]
            model["restraint"]["tare"].update(update)
            with self.assertRaises(ValueError):
                solve(model)
