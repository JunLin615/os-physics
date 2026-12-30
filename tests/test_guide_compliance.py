import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve


class GuideCompliance(unittest.TestCase):
    def setUp(self):
        self.case = dict(kind="stop_guide_path", times_s=[0., 1.], length_m=.02, width_m=.01,
                         E_Pa=70e9, stiffness_N_m3=5e12, normal=[3., 4., 0.],
                         histories=[dict(load_N=[0.]*2, skew_m=[0.]*2, free_m=[2e-9]*2)],
                         degree=3, pixels=8, panels=1)

    def test_uniform_translation(self):
        # Uniform pressure, rigid transverse translation -ny*p/G, nu=0.
        k = self.case["stiffness_N_m3"]
        free = 2e-9
        rigid = 1/k+.36*.02/70e9
        nominal = 1e-4*free/rigid
        for g in (1e12, 1e13, 1e15):
            out = solve(dict(self.case, guide_min_N_m3=g))
            lo, hi = out["impulse_N_s"]
            radius = .5*nominal*.8*np.sqrt(k/g)
            np.testing.assert_allclose([lo, hi], [nominal-radius, nominal+radius], rtol=1e-9)
            for actual in (g, 2*g, np.inf):
                self.assertLess(lo, 1e-4*free/(rigid+.64/actual))
                self.assertGreater(hi, 1e-4*free/(rigid+.64/actual))

    def test_nonuniform_tail(self):
        path = Path(__file__).parents[1]/"examples/stop_guide.json"
        case = dict(json.loads(path.read_text()), degree=3, pixels=12, panels=8,
                    elastic_range=dict(nu=[0., .1]), stiffness_range_N_m3=[4e12, 5e12])
        a, b = (solve(dict(case, guide_min_N_m3=g)) for g in (1e14, 1e15))
        self.assertGreater(a["tail_impulse_upper_N_s"], b["tail_impulse_upper_N_s"])
        self.assertGreater(a["impulse_N_s"][1], b["impulse_N_s"][1])

    def test_invalid(self):
        for g in (0., True, -1., [1.]):
            with self.assertRaisesRegex(ValueError, "guide_min"):
                solve(dict(self.case, guide_min_N_m3=g))
