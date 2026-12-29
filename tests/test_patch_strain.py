import json
from pathlib import Path
import unittest

import numpy as np

from os_physics.patch_motion import strain


class Gauge(unittest.TestCase):
    def setUp(self):
        self.data = json.loads((Path(__file__).resolve().parents[1]/"studies/patch_strain.json").read_text())

    def test_cancellation(self):
        r = strain(**self.data)
        np.testing.assert_allclose(r["fractions"], [2/3, 1/3])
        self.assertAlmostEqual(r["mean_strain"]*1e6, 1/3)
        del self.data["patch"]["gains"]
        r = strain(**self.data)
        self.assertAlmostEqual(r["mean_strain"]*1e6, 0)
        self.assertAlmostEqual(r["spatial_std"][1]*1e6, 2)

    def test_shear_and_rotation(self):
        x = np.array(self.data["surface"]["nodes_m"])
        self.data["displacement_m"][1] = np.cross([.003,.001,-.01], x)+x[:,1:2]*[4e-6,0,0]
        self.data.update(axis=[2,2,0], clock_pairs_s=[[0,0],[.5,.75],[1,1]])
        r = strain(**self.data)
        np.testing.assert_allclose(r["strain"], [0,1e-6,2e-6])
        self.assertAlmostEqual(r["mean_strain"]*1e6, .75)

    def test_incomplete(self):
        self.data["patch"]["nodes_m"][1][0] = 2
        r = strain(**self.data)
        self.assertEqual(r["status"], "incomplete")
        self.assertNotIn("strain", r)

    def test_bad_axes(self):
        for d in ([0,0,1], [0,0,0]):
            self.data["axis"] = d
            with self.assertRaises(ValueError):
                strain(**self.data)
