import unittest

import numpy as np

from benchmarks.base_probe_wave_centroid import shift, study


class Centroid(unittest.TestCase):
    def test_distance_to_disk_and_repaired_witness(self):
        points = np.array([[-1., -1.], [1., -1.], [-1., 1.], [1., 1.]])
        values = (points+1)[:, None]
        result = shift(points, values, 1., .00001, .0001, 80)
        self.assertEqual(result["status"], "resolved")
        lo, hi = result["shift_mm"]
        self.assertLessEqual(lo, np.sqrt(2)-1)
        self.assertGreaterEqual(hi, np.sqrt(2)-1)
        w = np.array(result["weights"])
        self.assertAlmostEqual(w.sum(), 1.)
        self.assertGreaterEqual(w.min(), 0.)
        offset = w @ result["witness_offsets_mm"]
        self.assertAlmostEqual(np.linalg.norm(offset), hi)
        self.assertLessEqual(np.linalg.norm(offset+1)+.00001, 1.+1e-13)

    def test_infeasible_or_limited(self):
        points = np.array([[-1., 0.], [1., 0.]])
        values = np.array([[[1.]], [[2.]]])
        self.assertEqual(shift(points, values, .5, .01, .001, 20)["status"], "excluded")
        self.assertEqual(shift(points, values, 1., .01, .001, 20)["status"], "unresolved")
        self.assertEqual(study(6)["status"], "excluded")
        with self.assertRaises(ValueError):
            study(limit=0)
