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
