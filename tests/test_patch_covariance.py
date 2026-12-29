from pathlib import Path
import unittest

import numpy as np

from os_physics.gmsh import _check, _patches, read


class Footprint(unittest.TestCase):
    def test_same_area_and_center(self):
        def rectangle(width, height, split):
            x = np.array([[-1, -1, 0], [1, -1, 0], [1, 1, 0], [-1, 1, 0], [0, 0, 0]])
            triangles = [[0, 1, 2], [2, 3, 0]] if not split else [
                [i, (i+1) % 4, 4] for i in range(4)]
            return _patches(x*[width/2, height/2, 0]+[4, 5, 6], {"pad": triangles})["pad"]

        expected = dict(area_m2=2., centroid_m=[4, 5, 6], outward_area_m2=[0, 0, 2],
                        tolerance_m=1e-12, tolerance_m2=1e-12)
        self.assertTrue(_check(rectangle(1, 2, True), **expected))
        expected.update(covariance_m2=np.diag([4, 1, 0])/12, covariance_tolerance_m2=1e-12)
        for split in (False, True):
            self.assertTrue(_check(rectangle(2, 1, split), **expected))
            self.assertFalse(_check(rectangle(1, 2, split), **expected))

    def test_registered_triangle(self):
        text = (Path(__file__).parents[1]/"examples/coupon.msh").read_text()
        placement = dict(local_frame="local", origin_m=[1, 2, 3], axes=[[0,1,0],[-1,0,0],[0,0,1]])
        target = 1e-4*np.array([[2, 1, 0], [1, 2, 0], [0, 0, 0]])/36
        spec = dict(area_m2=5e-5, centroid_m=[1-.01/3, 2+.01/3, 3],
                    tolerance_m=1e-12, tolerance_m2=1e-14, covariance_m2=target)
        def load():
            return read(text, "bench", .001, placement, {"clamp": spec})
        with self.assertRaisesRegex(ValueError, "both"):
            load()
        spec["covariance_tolerance_m2"] = 1e-15
        load()
        target[0, 1] *= -1
        target[1, 0] *= -1
        with self.assertRaisesRegex(ValueError, "clamp"):
            load()
        spec["covariance_m2"] = [1, 1, 1]
        with self.assertRaisesRegex(ValueError, "3x3"):
            load()
