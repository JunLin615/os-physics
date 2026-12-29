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
