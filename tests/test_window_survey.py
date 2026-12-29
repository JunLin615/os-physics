import unittest
import numpy as np
from benchmarks.window_survey import request
from os_physics.project import run


class Survey(unittest.TestCase):
    def test_plane(self):
        out = run(request(),"window_survey")
        self.assertAlmostEqual(out["datum"]["piston_m"]*1e9,50)
        np.testing.assert_allclose(out["datum"]["path_gradient"],[2e-6,-4e-6])
        np.testing.assert_allclose(np.array(out["residual_m"])*1e9,[-1,-1,1,1])
        np.testing.assert_allclose(np.array(out["residual_sigma_m"])*1e9,.5)
        self.assertAlmostEqual(out["datum"]["covariance"][0][0]*1e18,9.25)
        self.assertEqual(out["dof"],1)
        self.assertAlmostEqual(out["chi_square"],4)
        self.assertAlmostEqual(out["raw_chi_square"],50**2/9.25+4*(6**2+12**2+1))

    def test_piston(self):
        out = run(dict(request(),remove="piston",shared_m={}),"window_survey")
        self.assertAlmostEqual(out["datum"]["covariance"][0][0]*1e18,.25)
        self.assertAlmostEqual(out["chi_square"],4*(6**2+12**2+1))
        self.assertEqual(out["dof"],3)
        raw = run(dict(request(),remove="none"),"window_survey")
        self.assertEqual(raw["chi_square"],raw["raw_chi_square"])

    def test_reject(self):
        data = request()
        for change in (dict(frame="wrong"),dict(wavelength_m=4e-7),
                       dict(csv_text=data["csv_text"].replace("SW","SE")),
                       dict(shared_m=dict(bias={"NW":1e-9})),
                       dict(csv_text=data["csv_text"].replace("0.008","0.002"))):
            with self.assertRaises(ValueError):
                run(dict(data, **change),"window_survey")
