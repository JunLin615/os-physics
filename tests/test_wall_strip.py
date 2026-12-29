import json
from pathlib import Path
import unittest

import numpy as np

from os_physics.project import run
from os_physics import solve


class Strip(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"studies/wall_strip.json").read_text())
        self.strip = self.case["wall_strip"]

    def test_free(self):
        del self.strip["anchors"]["end"]
        data = run(self.case,"exchanger")
        tip = data["strip"]["solution"]["displacement_m_rad"][-1]
        # Insulated ends imply equal integrated heat on each face.
        theta = -self.strip["alpha_per_K"]*data["exchanged_W"]/(.012*14)
        self.assertAlmostEqual(tip[2],theta,places=11)
        self.assertAlmostEqual(tip[0],.3*16e-6*(np.mean(data["wall_midplane_K"])-295),places=12)
        self.assertEqual(solve(data["strip"]["model"]),data["strip"]["solution"])

    def test_restraint(self):
        self.case["cells"] = 1
        self.strip["anchors"]["end"] = dict(point_m=[.3,0], tolerance_m=1e-9, fixed_axes=[0,1,2])
        data = run(self.case,"exchanger")["strip"]
        temperatures = np.array([data["cold_face_K"][0],data["mean_K"][0],data["hot_face_K"][0]])
        expected = -190e9*16e-6*(temperatures-295)
        np.testing.assert_allclose(data["corrected_sections"][0]["normal_Pa"][0],expected)

    def test_projection(self):
        result = run(self.case,"exchanger")
        data = result["strip"]
        # Direct two-segment quadrature of thermal strain and moment.
        x,w = np.polynomial.legendre.leggauss(3)
        y = np.r_[x-1,x+1]*.003/4
        for i,mid in enumerate(result["wall_midplane_K"]):
            temp = np.interp(y,[-.0015,0,.0015],[data["cold_face_K"][i],mid,data["hot_face_K"][i]])
            self.assertAlmostEqual(data["mean_K"][i], np.tile(w,2)@temp/4)
            self.assertAlmostEqual(data["gradient_K_m"][i], np.tile(w,2)@(temp*y)*3/.003**2, places=6)
            section = np.asarray(data["corrected_sections"][i]["normal_Pa"])[0]
            original = np.asarray(data["solution"]["sections"][i]["normal_Pa"])[0]
            self.assertAlmostEqual((section@[1,2,1])/4,original.mean(),places=6)
