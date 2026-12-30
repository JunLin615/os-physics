import unittest

import numpy as np

from benchmarks.stop_footprint import studies
from benchmarks.stop_hidden import setup
from benchmarks.stop_line import peak_case, study


class StopLine(unittest.TestCase):
    def test_uniform(self):
        _, truth = setup(1)
        for depth in (None, 0):
            out = study(load_N=0., order=2, depth=depth)
            self.assertAlmostEqual(out["impulse_N_s"], truth["impulse_N_s"], places=10)
            np.testing.assert_allclose(out["center_m"], [.02, .005, .005], atol=1e-12)
            self.assertAlmostEqual(out["half_window_s"], .25, places=10)

    def test_guide_and_moment(self):
        case = peak_case(2, 1, 1, -.25, .5, [1, 1], None)
        np.testing.assert_allclose(sorted(q[1] for q in case["prescribed_m"]), [-1.25e-10]*2+[1.25e-10]*2)
        for n, sign in ((1, -1), (2, 1)):
            out = study(layers=n, skew_nm=-.25)
            self.assertGreater(sign*(out["center_m"][2]-.005), 5e-6)
            force = -np.array([.6, .8, 0.])*out["impulse_N_s"]
            np.testing.assert_allclose(np.cross(out["center_m"], force), out["moment_N_m_s"], atol=1e-15)

    def test_sampled_path(self):
        out = study(axial=1, depth=0, order=24)
        path = list(studies(1, 1))[-1]
        self.assertAlmostEqual(out["impulse_N_s"], path["impulse_N_s"], delta=5.e-5)
