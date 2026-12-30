import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve


class GridProbes(unittest.TestCase):
    def test_cube(self):
        data = json.loads((Path(__file__).parents[1]/"examples/cube_probe.json").read_text())
        row = solve(data)["grid_probes"]["sensor"]
        self.assertEqual(row["cells"], [24, 25, 28, 29])
        self.assertEqual(row["weights"], [.25]*4)
        self.assertAlmostEqual(row["temperature_K"], 300.00465754153, places=9)
        self.assertAlmostEqual(row["series"]["rise_K"], .004129361815, places=11)
        self.assertLess(row["series"]["truncation_radius_K"], 2.6e-6)

    def test_uniform_source_six_directions(self):
        grid = dict(shape=[2, 3, 4], spacing_m=[.1, .2, .3], generation_W_m3=25., k_W_mK=2.)
        extent = np.multiply(grid["shape"], grid["spacing_m"])
        box = dict(frame="local", low_m=(.1*extent).tolist(), high_m=(.6*extent).tolist(),
                   modes_xyz=[32]*3)
        for i, axis in enumerate("xyz"):
            for sign in "-+":
                grid["faces"] = {axis+sign: dict(temperature_K=290.)}
                obs = solve(dict(kind="thermal", grid=grid, grid_probes=dict(a=box)))["grid_probes"]["a"]
                a, b = (.1, .6) if sign == "-" else (.4, .9)
                exact = 12.5*extent[i]**2*((a+b)/2-(a*a+a*b+b*b)/6)
                ref = obs["series"]
                self.assertLess(abs(ref["rise_K"]-exact), ref["truncation_radius_K"])
                self.assertAlmostEqual(sum(obs["weights"]), 1.)

    def test_partial_transient(self):
        grid = dict(shape=[2, 1, 1], spacing_m=[1]*3, k_W_mK=1., capacity_J_m3K=1.)
        box = dict(frame="local", low_m=[.5, 0, 0], high_m=[2, 1, 1])
        data = dict(kind="thermal", grid=grid, initial_K=[300., 330.], times_s=[0., 1.],
                    grid_probes=dict(a=box))
        row = solve(data)["grid_probes"]["a"]
        np.testing.assert_allclose(row["weights"], [1/3, 2/3])
        np.testing.assert_allclose(row["history_K"], [320., 315+5/3])
        box["modes_xyz"] = [2]*3
        with self.assertRaisesRegex(ValueError, "steady"):
            solve(data)

    def test_reject_unsupported(self):
        grid = dict(shape=[2, 1, 1], spacing_m=[1]*3, k_W_mK=1.,
                    faces={"x-": dict(temperature_K=300.)})
        box = dict(frame="local", low_m=[.5, 0, 0], high_m=[2, 1, 1], modes_xyz=[4]*3)
        data = dict(kind="thermal", grid=grid, grid_probes=dict(a=box))
        for change in (dict(frame="bench"), dict(high_m=[3, 1, 1]), dict(low_m=[2, 0, 0]),
                       dict(modes_xyz=[1, True, 4])):
            with self.assertRaises(ValueError):
                solve(dict(data, grid_probes=dict(a=dict(box, **change))))
        for change in (dict(power_W=[1, 0]), dict(grid=dict(grid, k_W_mK=[1., 2.])),
                       dict(grid=dict(grid, contacts=[[0, 1, .01]]))):
            with self.assertRaisesRegex(ValueError, "series"):
                solve(dict(data, **change))
