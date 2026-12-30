import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve


class PathCheck(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/stop_guide_path.json").read_text())

    def test_gradient_reversal(self):
        out = solve(self.case)
        self.assertGreater(out["intervals"][0]["offset_m"][1][0], 0.)
        self.assertLess(out["intervals"][2]["offset_m"][1][1], 0.)
        self.assertLess(out["offset_m"][1][0], 0.)
        self.assertGreater(out["offset_m"][1][1], 0.)

    def test_nonuniform_quadratic(self):
        # d rises as 1+t² from 0 to 1, then returns as 1+(3-t)²/4.
        path = dict(free_m=[1e-9, 2e-9, 1e-9], load_N=[0]*3, skew_m=[0]*3)
        out = solve(dict(self.case, nu=0., histories=[path], degree=3, panels=3,
                         times_s=[0, 1, 3], time_curvature=[1., -1.]))
        force = 1e-9*1e-4/(2e-13+.36*.02/7e10)
        for row, dt in zip([out, *out["intervals"]], (3, 1, 2)):
            np.testing.assert_allclose(row["impulse_N_s"], force*dt*4/3, rtol=1.e-6)

    def test_symmetry(self):
        history = dict(free_m=[-4.5e-9, 1.5e-9, -4.5e-9], load_N=[.5]*3,
                       skew_m=[-2.5e-10]*3, axial_strain_gradient_per_m=[[0., -1.e-5]]*3)
        case = dict(self.case, degree=3, pixels=16, panels=6)
        for key in ("times_s", "histories", "time_curvature"):
            case.pop(key)
        a = solve(dict(case, times_s=[-.5, 0., .5], histories=[history], time_curvature=[-1., 1.]))
        vertex = dict(load_N=.5, skew_m=-2.5e-10, gap_change_m=0., axial_strain_gradient_per_m=[0., -1.e-5])
        b = solve(dict(case, kind="stop_guide", time_range_s=[-.5, .5], half_window_s=.5,
                       peak_m=1.5e-9, fall_m_s2=24e-9, vertices=[vertex]))
        np.testing.assert_allclose(a["offset_m"], b["offset_m"], rtol=1.e-8)
