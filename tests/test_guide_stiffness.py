import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve
from os_physics.stop_guide import _pressure_ranges


class GuideSpring(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/stop_guide.json").read_text())
        self.case.update(degree=3, panels=12, pixels=16)

    def test_pixel_shift(self):
        # d is 1 on just one of four pixels, unchanged over time.
        # k=4 vs nominal 2. The shifted pressure is 3 there.
        d = np.zeros((1, 2, 2, 2))
        d[:, :, 0, 1] = 1.
        moment = np.array([2., -1., 1.])
        zeros = np.zeros((1, 2))
        values, square = _pressure_ranges(d, np.tile(moment, (1, 2, 1)), zeros, zeros, 2., 2., [2., 4.])
        np.testing.assert_allclose(values, [moment, 1.5*moment])
        np.testing.assert_allclose(square, [1.])

    def test_uniform_grid(self):
        case = dict(self.case, vertices=[dict(load_N=0., skew_m=0., gap_change_m=0.)],
                    stiffness_range_N_m3=[4.e12, 6.e12], elastic_range=dict(E_Pa=[65e9, 75e9]))
        lo, hi = solve(case)["impulse_N_s"]
        self.assertGreater(lo, 0.)
        for e in np.linspace(65e9, 75e9, 5):
            for k in np.linspace(4e12, 6e12, 5):
                exact = (4/3)*.25*1.5e-9*1.e-4/(1/k+.36*.02/e)
                self.assertLess(lo, exact)
                self.assertGreater(hi, exact)

    def test_single_and_inputs(self):
        ref = solve(self.case)
        same = solve(dict(self.case, stiffness_range_N_m3=[5.e12]*2))
        np.testing.assert_allclose(same["offset_m"], ref["offset_m"])
        for bad in ([-1, 2], [4, 1], [1], 5., [True, 1]):
            with self.assertRaises(ValueError):
                solve(dict(self.case, stiffness_range_N_m3=bad))
