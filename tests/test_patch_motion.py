import json
from pathlib import Path
import unittest
import numpy as np

from os_physics.project import run


class Motion(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).resolve().parents[1]/"studies/patch_motion.json").read_text())

    def test_hinge(self):
        r = run(self.case, "patch_motion")["relative"]
        np.testing.assert_allclose(r["mean_m"], [0, 0, 1e-9], atol=1e-22)
        np.testing.assert_allclose(r["mean_rad"], [0, -3e-9, 0], atol=1e-22)
        self.assertAlmostEqual(r["temporal_std_m"][2]*1e9, 1/np.sqrt(3))

    def test_rigid(self):
        xyz = np.array(self.case["surface"]["nodes_m"])
        self.case["displacement_m"][1] = np.cross([1e-6, 2e-6, -3e-6], xyz)+[1e-5, 0, -3e-5]
        r = run(self.case, "patch_motion")
        for key in ("translation_m", "rotation_rad"):
            np.testing.assert_allclose(r["relative"][key], 0, atol=1e-19)
        self.assertLess(max(r["sensor"]["residual_rms_m"]), 1e-19)

    def test_expansion(self):
        self.case["displacement_m"][1] = np.array(self.case["surface"]["nodes_m"])*1e-6
        r = run(self.case, "patch_motion")
        # On a right unit triangle Var(x) = Var(y) = 1/18.
        self.assertAlmostEqual(r["sensor"]["residual_rms_m"][1]*1e6, 1/3)

    def test_missing(self):
        self.case["sensor"]["nodes_m"][2][0] = 3
        r = run(self.case, "patch_motion")
        self.assertIsNone(r["relative"])
        self.assertAlmostEqual(r["sensor"]["uncovered_m2"], .25)
        self.assertEqual(r["sensor"]["uncovered_faces"], [0])

    def test_time(self):
        with self.assertRaises(ValueError):
            run(dict(self.case, times_s=[0, 0]), "patch_motion")

    def test_linear_gain(self):
        # Density proportional to local x gives a Dirichlet(2,1,1)
        # distribution, Var(x)=1/20 and Var(y)=3/80.
        self.case["sensor"]["gains"] = [0,0,1e300]
        r = run(self.case, "patch_motion")
        self.assertAlmostEqual(r["sensor"]["effective_area_m2"], 1/6)
        np.testing.assert_allclose(r["sensor"]["centroid_m"], [1.5,.25,0])
        self.assertAlmostEqual(r["relative"]["mean_m"][2]*1e9, 1.5)
        self.case["displacement_m"][1] = np.array(self.case["surface"]["nodes_m"])*1e-6
        r = run(self.case, "patch_motion")
        self.assertAlmostEqual(r["sensor"]["residual_rms_m"][1]*1e6, np.sqrt(7/80))

    def test_gain_rigid(self):
        xyz = np.array(self.case["surface"]["nodes_m"])
        self.case["displacement_m"][1] = np.cross([1e-6, 2e-6, -3e-6], xyz)
        self.case["reference"]["gains"] = [1,2,3]
        self.case["sensor"]["gains"] = [1,0,0]
        r = run(self.case, "patch_motion")
        np.testing.assert_allclose(r["relative"]["translation_m"], 0, atol=1e-19)

    def test_gain_validation(self):
        for bad in ([0,0,0], [1], [0,-1,1], [0,0,np.inf]):
            self.case["sensor"]["gains"] = bad
            with self.assertRaises(ValueError):
                run(self.case, "patch_motion")
