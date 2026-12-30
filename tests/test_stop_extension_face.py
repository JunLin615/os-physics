import unittest

import numpy as np

from benchmarks.stop_extension_face import crest, study
from benchmarks.stop_ramp import slab


class Face(unittest.TestCase):
    def test_equivalent_uniform_strain(self):
        row = crest()
        z, w = np.polynomial.legendre.leggauss(32)
        rise = slab(.01*(1+z), np.array([0., row["time_s"]]), 128)[1]
        strain = lambda t: (17.5-2*t)*t*1e-6
        self.assertAlmostEqual(row["axial_extension_m"], .01*w @ strain(rise), delta=1e-16)
        self.assertAlmostEqual(.02*strain(row["equivalent_rise_K"]),
                               row["axial_extension_m"], delta=1e-16)

    def test_missed_contact(self):
        r = study(gap_nm=425.08)
        self.assertGreater(r["detached_vertex_max_m"], 425.08e-9)
        clip, *sampled = r["rows"]
        self.assertGreater(clip["compression_N"], 1e-5)
        self.assertLess(clip["residual_N"], 1e-9)
        for row in sampled:
            self.assertEqual(row["compression_N"], 0.)
        for row in study(gap_nm=428.)["rows"]:
            self.assertEqual(row["compression_N"], 0.)
