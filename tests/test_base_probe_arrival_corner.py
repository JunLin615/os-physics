import unittest

import numpy as np

from benchmarks.base_probe_arrival_corner import CORNER, GATES, study
from benchmarks.base_probe_arrival_plane import END, _solve, loads, readout, study as plane


class Corner(unittest.TestCase):
    def test_causal_guard_and_prearrival_control(self):
        self.assertLess(END, GATES[1, 0]*1e-6)
        self.assertAlmostEqual(CORNER, .0047139531358157)
        result = study(3, 2)
        np.testing.assert_allclose(result["xy_side_m"][0], plane(3, 2)["side_mean_m"][-1])
        self.assertEqual(result["absolute_induced_m"][0][2], 0.)
        self.assertEqual(result["absolute_induced_m"][2][2], result["xz_side_m"][2][1])
        with self.assertRaises(ValueError):
            _solve(3, 2, 5, False, np.array([[4700, 4715]]), CORNER)

    def test_absent_shear_traction_and_mirror_readout(self):
        args = np.array([.05, .15]), np.array([.002, .0047]), .01
        full = loads(*args)
        pure = loads(*args, axial_only=True)
        np.testing.assert_array_equal(pure[0], 0.)
        self.assertGreater(np.linalg.norm(full[0]), 0.)
        np.testing.assert_array_equal(pure[1], full[1])
        for y in (.056, .073, .1):
            np.testing.assert_allclose(readout(5, 4, y), readout(5, 4, .1-y)[::-1], atol=1e-13)
