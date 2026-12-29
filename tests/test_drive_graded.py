from importlib.util import find_spec
import unittest

import numpy as np

from benchmarks.drive_graded import compare, graded


class GradedBed(unittest.TestCase):
    def test_centroid_and_coverage(self):
        for grade in [-1., .3, 1.]:
            setup = graded(2, [500], grade)
            spring = setup["springs"][0]
            xyz = np.array(setup["structure"]["nodes_m"])[np.array(spring["dofs"])//3]
            w = np.array(spring["weights"])
            self.assertTrue(np.all(w > 0))
            self.assertAlmostEqual(w.sum(), 1.)
            np.testing.assert_allclose(w @ xyz, [0., .015+.005*grade, .01])
        with self.assertRaises(ValueError):
            graded(1, [100], -1.1)

    @unittest.skipUnless(find_spec("skfem"), "optional scikit-fem")
    def test_reflection_symmetry(self):
        left, right = [next(compare(1, [1090], g)) for g in (-.9, .9)]
        self.assertAlmostEqual(left["hex_rad"], right["hex_rad"], delta=1e-11)
        self.assertLess(abs(left["imbalance_W"]), 1e-10)

    def test_consistent_bed(self):
        from benchmarks.face_drive import integrated
        from os_physics import solve
        from os_physics.support_drive import _bed
        case = integrated(1, [1200], .9)
        mesh = case["structure"]
        xyz = np.array(mesh["nodes_m"])
        bed = _bed(mesh, mesh["fixed"], np.zeros(xyz.size), case["face_springs"])[2::3, 2::3]
        y = xyz[:, 1]/.03
        # Integrate 1, y and y² against 1 + grade*(2y-1), y in [0,1].
        self.assertAlmostEqual(bed.sum()/9e7, 1)
        self.assertAlmostEqual((bed @ y).sum()/9e7, .5+.9/6)
        self.assertAlmostEqual(y @ (bed @ y)/9e7, 1/3+.9/6)
        row = solve(case)["samples"][0]
        self.assertLess(abs(row["imbalance_W"]), 1e-10)
        self.assertLess(row["max_residual_N"], 1e-8)
        case["face_springs"].append(case["face_springs"][0])
        with self.assertRaisesRegex(ValueError, "exterior"):
            solve(case)
