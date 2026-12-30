import unittest

from benchmarks.panel_patch import response
from benchmarks.panel_volume import model


class SplitFilm(unittest.TestCase):
    def test_reflection(self):
        left = response(12, 8, (0., .5), depth_contrast=.5)
        right = response(12, 8, (.5, 1.), depth_contrast=-.5)
        self.assertAlmostEqual(left(80+4j), right(80+4j), places=13)
        self.assertGreater(abs(left(80)-response(12, 8, (0., .5), depth_contrast=-.5)(80)), 1e-6)

    def test_unresolved_depth(self):
        for c in (-1., 1.):
            flat = response(12, 1, (0., .5), depth_contrast=c)
            self.assertAlmostEqual(flat(140.), response(12, 1, (0., .5))(140.), places=13)
            with self.assertRaises(ValueError):
                model(4, 4, 2, depth_contrast=c)

    def test_both_methods(self):
        for c in (-.5, .5):
            f = response(32, 16, (0., .5), to_bead=.1, rejected=.05, depth_contrast=c)
            g = model(8, 20, 8, depth_contrast=c)
            self.assertLess(abs(f(80+10j)-g(80+10j)), 5e-6)
