import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve
from os_physics.stop_chord import _cross


class ChordLoad(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/stop_chord.json").read_text())

    def test_tangent_transition(self):
        out = solve(self.case)
        np.testing.assert_allclose(out["impulse_N_s"], 1/6)
        self.assertEqual(out["impulse_error_N_s"], 0.)
        one = solve(dict(self.case, times_s=[0, 1], penetration_m=self.case["penetration_m"][::2],
                         time_curvature=[1], residual_compliance_J=[0, 0]))
        self.assertAlmostEqual(one["chord_impulse_N_s"], .25)
        self.assertLess(one["impulse_N_s"][0], 1/6)
        self.assertGreater(one["impulse_N_s"][1], 1/6)

    def test_crossed_triangles(self):
        x = np.array([-.5, .5, -.5])
        self.assertAlmostEqual(_cross(x, -x), 1/96)
        self.assertEqual(_cross(x, x), 0.)
        # E[xy] = 1/12, positive everywhere.
        self.assertAlmostEqual(_cross(np.eye(3)[1], -np.eye(3)[2]), 1/12)

    def test_residual_constant(self):
        # Unit bulk and integrated face spring, total force 2. Exact u=1,
        # observed u=9/8, residual=1/4. The factor 1/4 is sharp.
        out = solve(dict(self.case, stiffness_N_m3=2., penetration_m=[[1.125]*3]*3,
                         residual_compliance_J=[1/16]*3))
        np.testing.assert_allclose(out["impulse_N_s"], [1., 1.25])

    def test_moving_cut(self):
        # Prescribed d=x+t-1, impulse=1/12, x centroid=3/5.
        for n in (4, 16):
            t = np.linspace(0., 1., n+1)
            out = solve(dict(self.case, stiffness_N_m3=2., times_s=t.tolist(),
                             penetration_m=(np.eye(3)[1]+t[:, None]-1.).tolist(),
                             time_curvature=None, residual_compliance_J=[0.]*(n+1)))
            self.assertLess(out["impulse_N_s"][0], 1/12)
            self.assertGreater(out["impulse_N_s"][1], 1/12)
            lo, hi = out["impulse_center_m"][0]
            self.assertLess(lo, .6)
            self.assertGreater(hi, .6)
        self.assertLess(hi-lo, .13)

    def test_invalid(self):
        for change in (dict(time_curvature=[1.01, 0]), dict(residual_compliance_J=[0, -.1, 0]),
                       dict(stiffness_N_m3=-1), dict(faces=[[0, 0, 1]])):
            with self.assertRaises(ValueError):
                solve(dict(self.case, **change))
