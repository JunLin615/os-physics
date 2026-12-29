import math
import unittest

import numpy as np

from benchmarks.pad_exposure import pulse, compare
from os_physics.planes import solve


class SensorPlanes(unittest.TestCase):
    def setUp(self):
        self.x = np.array([[x,y,0.] for x in (0.,1.,2.,3.) for y in (-1.,1.)])
        self.case = dict(frame="bench", source="synthetic", points_m=self.x, baseline_m=2.,
                         near=dict(indices=[0,1,2,3], probe=0),
                         far=dict(indices=[4,5,6,7], probe=4))

    def test_rigid_rotation_and_translation_once(self):
        angle = .2
        c, s = math.cos(angle), math.sin(angle)
        moved = self.x @ np.array([[c,0,-s],[0,1,0],[s,0,c]]) + [.1,-.3,.4]
        r = solve(**self.case, displacement_m=moved-self.x)
        self.assertAlmostEqual(r["reading_rad"], math.atan(s))
        self.assertAlmostEqual(r["common_rad"], r["reading_rad"])
        for key in ("local_rad","residual_rad"):
            self.assertAlmostEqual(r[key], 0.)
        for key in ("near","far"):
            np.testing.assert_allclose(r[key]["relative"]["rotation"], np.eye(3), atol=1e-14)
            np.testing.assert_allclose(r[key]["relative"]["translation_m"], 0., atol=1e-14)

    def test_warp_and_offset(self):
        d = np.zeros_like(self.x)
        d[4:,2] = .03 + np.array([.01,-.01,-.01,.01])
        r = solve(**self.case, displacement_m=d)
        self.assertAlmostEqual(r["far"]["sag_pv_m"], .02)
        self.assertAlmostEqual(r["reading_rad"], math.atan(-.02))
        self.assertAlmostEqual(r["local_rad"]+r["common_rad"], math.atan(-.015))
        self.assertAlmostEqual(r["residual_rad"], math.atan(-.02)-math.atan(-.015))

    def test_coverage(self):
        for change in (dict(baseline_m=0.), dict(near=dict(indices=[0,1,4],probe=0)),
                       dict(far=dict(indices=[4,5,6],probe=7))):
            with self.assertRaises(ValueError):
                solve(**(self.case | change), displacement_m=np.zeros_like(self.x))

    def test_refinement_preserves_linear_load(self):
        m = pulse("inner", 1, 8, layers=2, extra_x_m=[.012, .015])
        p = np.asarray(m["steps"][1]["extra_power_W"])
        x = np.asarray(m["structure"]["nodes_m"])[:,0]
        self.assertAlmostEqual(p @ x, .5*.04*2/3)
        r = compare(m)
        self.assertAlmostEqual(r["input_J"], 20.)
        sensor = r["planes"]
        self.assertAlmostEqual(sensor["reading_rad"], sensor["common_rad"]+
                               sensor["local_rad"]+sensor["residual_rad"])
