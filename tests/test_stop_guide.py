import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import capabilities, solve


class Guide(unittest.TestCase):
    def setUp(self):
        self.model = json.loads((Path(__file__).parents[1]/"examples/stop_guide.json").read_text())

    def test_hull(self):
        self.assertIn("stop_guide", capabilities())
        out = solve(self.model)
        np.testing.assert_allclose(out["offset_m"][1], [132.9864e-6, 469.2577e-6], rtol=1.e-6)

    def test_uniform_short_window(self):
        # Change geometry, stiffness, duration and load law independently.
        # d stays positive. Integrate the series compliance solution.
        model = dict(self.model, length_m=.03, width_m=.015, normal=[4., -3., 0.],
                     E_Pa=4.e10, stiffness_N_m3=4.e12, time_range_s=[-2., 2.], half_window_s=2.,
                     peak_m=5.e-8, fall_m_s2=2.e-9, panels=1, pixels=12, degree=3,
                     vertices=[dict(load_N=0., skew_m=0., gap_change_m=1.e-8)])
        expected = (.015**2*4.*(4.e-8-2.e-9*4/3))/(1/4.e12+.8**2*.03/4.e10)
        out = solve(model)
        np.testing.assert_allclose(out["impulse_N_s"], expected, rtol=2.e-6)
        np.testing.assert_allclose(out["offset_m"], 0., atol=1.e-8)
        self.assertIsNone(out["tail_clearance_m"])
        self.assertEqual(out["tail_impulse_upper_N_s"], 0.)

    def test_similarity(self):
        # Scale length and time by 2, preserve strain and stress.
        a = dict(self.model, degree=3, panels=8, pixels=10)
        vertices = [dict(load_N=v["load_N"]*4, skew_m=v["skew_m"]*2, gap_change_m=v["gap_change_m"]*2)
                    for v in a["vertices"]]
        b = dict(a, vertices=vertices, length_m=.04, width_m=.02, stiffness_N_m3=2.5e12,
                 half_window_s=1., time_range_s=[-8.75, 11.25], peak_m=3.e-9, fall_m_s2=1.2e-8)
        first, second = solve(a), solve(b)
        for key, scale in (("offset_m", 2), ("impulse_N_s", 8), ("centered_moment_N_m_s", 16)):
            np.testing.assert_allclose(np.array(first[key])*scale, second[key], rtol=1.e-8)

    def test_open_or_invalid(self):
        model = dict(self.model, degree=3, pixels=8, panels=4)
        self.assertIsNone(solve(dict(model, peak_m=-1.e-7))["offset_m"])
        for update in (dict(vertices=[]), dict(time_range_s=[-.1, .5]), dict(normal=[1., 0., 1.]),
                       dict(pixels=True), dict(fall_m_s2=0.), dict(vertices=[{}]), dict(E_Pa=-1)):
            with self.assertRaises(ValueError):
                solve(dict(model, **update))
