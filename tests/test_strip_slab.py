import unittest

import numpy as np

from benchmarks.shoe_strip_slab import slab, compare


class Slab(unittest.TestCase):
    def test_insulated_capacity(self):
        t = np.array([1000., 2000.])
        step, integral = slab(8, 0.)(np.array([0.]), t)
        self.assertAlmostEqual(step[0, 1]-step[0, 0], 10*1000/(1e6*.02))
        self.assertAlmostEqual(integral[0, 1]-integral[0, 0], 1000*step.mean())

    def test_constant_flux(self):
        step, _ = slab(16, 5000.)(np.array([0.]), [0., 1e4])
        self.assertEqual(step[0, 0], 0.)
        self.assertAlmostEqual(step[0, 1], 10/5000, delta=1e-13)

    def test_depth(self):
        r = compare(bins=2, level=0, modes=8, depths=(16, 128), baths=(0.,))
        for key in ("end_K", "exposure_K"):
            a, b = [abs(s["binned"][key]-r["half_space"][key]) for s in r["slab"]]
            self.assertLess(b, a)
        with self.assertRaises(ValueError):
            slab(1, -1.)
