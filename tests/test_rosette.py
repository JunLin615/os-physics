import json
from pathlib import Path
import unittest
import numpy as np
from os_physics import solve


def example(name):
    return json.loads((Path(__file__).parents[1]/"examples"/(name+".json")).read_text())


class Rosette(unittest.TestCase):
    def test_fe(self):
        fields = solve(example("gauge"))["fields"]["structure"]["strain_gauges"]
        request = example("rosette")
        request.update(directions=[row["axis"] for row in fields.values()],
                       readings=[row["strain"] for row in fields.values()])
        result = solve(request)
        np.testing.assert_allclose(result["strain"],[0,2e-4,0],atol=1e-15)
        self.assertAlmostEqual(abs(result["principal"]["axis"][1]),1)
        self.assertAlmostEqual(result["principal"]["contrast_radius"]*1e6,2*6**.5)
        self.assertAlmostEqual(result["covariance"][2][2]*1e12,6)

    def test_shear(self):
        request = dict(example("rosette"), readings=[0,1e-4,0])
        result = solve(request)
        self.assertAlmostEqual(result["strain"][2],2e-4)
        self.assertAlmostEqual(result["principal"]["angle_rad"],np.pi/4)
        result = solve(dict(request,readings=[1e-4,1e-4,1.01e-4]))
        self.assertIsNone(result["principal"]["axis"])

    def test_rank(self):
        request = dict(example("rosette"), directions=[[1,0,0],[-1,0,0],[0,1,0]])
        result = solve(request)
        self.assertEqual(result["rank"],2)
        self.assertIsNone(result["strain"])
        self.assertAlmostEqual(abs(result["nullspace"][0][2]),1)
        self.assertAlmostEqual(result["chi_square"],5000)
        with self.assertRaisesRegex(ValueError,"plane"):
            solve(dict(request,directions=[[1,0,0],[0,1,0],[0,0,1]]))

    def test_shared_rotation(self):
        case = dict(example("rosette"), angle_covariance_rad2=np.full((3,3),1e-4).tolist())
        result = solve(case)
        # Fixed readings. Rotating the entire grid rotates the recovered tensor.
        np.testing.assert_allclose(np.sum(result["angle_jacobian_per_rad"],axis=1),
                                   [0,0,-4e-4],atol=1e-16)
        self.assertAlmostEqual(result["angle_contribution"][2][2]*1e12,16)
        self.assertAlmostEqual(result["covariance"][2][2]*1e12,22)
        case["radius_sigma"] = 50
        self.assertIsNone(solve(case)["principal"]["axis"])

    def test_redundant_rotation(self):
        theta = np.array([0,.7,1.45,2.25])
        case = dict(example("rosette"), readings=[0,1e-4,2e-4,8e-5],
                    covariance=((np.diag([1,2,3,4])+1)*1e-12).tolist())
        def rotated(a):
            return dict(case,directions=np.column_stack((np.cos(a),np.sin(a),np.zeros(4))).tolist())
        result = solve(dict(rotated(theta),angle_covariance_rad2=(np.eye(4)*1e-6).tolist()))
        self.assertGreater(result["chi_square"],1)
        for i,h in enumerate(np.eye(4)*1e-5):
            diff = np.subtract(solve(rotated(theta+h))["strain"],solve(rotated(theta-h))["strain"])
            np.testing.assert_allclose(np.array(result["angle_jacobian_per_rad"])[:,i],
                                       diff/2e-5,atol=1e-12)

    def test_bad_angle_covariance(self):
        for cov in (np.eye(2),np.diag([1,-1,1]),np.tril(np.ones((3,3)))):
            with self.assertRaisesRegex(ValueError,"angle covariance"):
                solve(dict(example("rosette"),angle_covariance_rad2=cov.tolist()))
