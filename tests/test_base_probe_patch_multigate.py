import unittest

import numpy as np

from benchmarks.base_probe_patch_gain import ranges, study


class Multigate(unittest.TestCase):
    def test_separate_gain_fits_do_not_imply_joint_fit(self):
        clock = np.array([0., 1.])
        traces = np.ones((2, 4))
        target = [1., 1., 2., 2.]

        def solve(index):
            values = target[index]
            errors = np.zeros(len(values))
            return ranges(clock, traces[:, index], values, [.5, 2.], .01, errors, errors, 1)

        self.assertEqual(solve(slice(2)), [[0., 1.]])
        self.assertEqual(solve(slice(2, 4)), [[0., 1.]])
        self.assertEqual(solve(slice(None)), [])

    def test_crop_both_ends(self):
        result = study(1, 2, 9, 10, offset=.01, tolerance=.01, shifts=(-.005, .015))
        np.testing.assert_allclose(result["covered_s"], [.003, .055])
        np.testing.assert_allclose(result["shifts_s"], [0., -.005, .015])
        self.assertEqual(len(result["witnesses"][0]["worst_m"]), 6)
        for shift in (.00105, .061):
            with self.assertRaises(ValueError):
                study(1, 2, 9, 10, offset=.01, shifts=(shift,))
