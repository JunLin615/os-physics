import json
from pathlib import Path
import unittest

import numpy as np
from scipy.optimize import brentq

from os_physics import solve


SIGMA = 5.670374419e-8


def case(bc):
    return dict(kind="thermal", grid=dict(shape=[1, 1, 1], spacing_m=[.2, .5, .25],
                                         k_W_mK=.5, faces={"x+": bc}))


class SurfaceCooling(unittest.TestCase):
    def test_known_surface_temperature_and_opposing_rates(self):
        data = case(dict(emissivity=.8, surroundings_K=280, h_W_m2K=10, ambient_K=325))
        # A surface cooler than air can still remove net heat.
        radiated = .8*SIGMA*(320**4-280**4)
        flux = radiated-50
        data["grid"]["faces"]["x-"] = dict(flux_W_m2=flux)
        out = solve(data)
        surface = out["surface_exchange"]["x+"]
        self.assertAlmostEqual(surface["temperature_K"][0], 320)
        self.assertAlmostEqual(surface["convection_W"][0], -50/8)
        self.assertAlmostEqual(surface["radiation_W"][0], radiated/8)
        self.assertAlmostEqual(out["temperature_K"][0], 320+.2*flux)
        self.assertAlmostEqual(out["environment_W"][0], flux/8)

    def test_corner_cells_and_geometry(self):
        data = case(dict(emissivity=.7, surroundings_K=280))
        data["grid"].update(shape=[1, 2, 1], origin_m=[1, 2, 3], k_W_mK=[1, 2])
        data["grid"]["faces"]["z-"] = dict(emissivity=.6, surroundings_K=400)
        data["fixed_K"] = {"0": 345, "1": 345}
        out = solve(data)
        totals = np.zeros(2)
        for key, eps, sky, area, width in (("x+", .7, 280, .125, .2),
                                           ("z-", .6, 400, .1, .25)):
            row = out["surface_exchange"][key]
            self.assertEqual(row["nodes"], [0, 1])
            self.assertEqual(row["centers_m"][1][0 if key == "x+" else 2],
                             1.2 if key == "x+" else 3)
            for i, k in enumerate((1, 2)):
                temp = brentq(lambda t: 2*k/width*(345-t)-eps*SIGMA*(t**4-sky**4), 280, 400)
                self.assertAlmostEqual(row["temperature_K"][i], temp)
                totals[i] += area*2*k/width*(345-temp)
        np.testing.assert_allclose(out["sink_W"], -totals)

    def test_fan_history_and_energy_paths(self):
        data = json.loads((Path(__file__).parents[1]/"examples/thermal-surface.json").read_text())
        data["convection"] = [[0, .01, 300]]
        out = solve(data)
        face = out["surface_exchange"]["x+"]
        self.assertEqual(face["convection_start"], 1)
        self.assertEqual(face["radiation_start"], 0)
        for i, h in enumerate([0, 10, 30]):
            cell = out["history_K"][i+1][1]
            t = face["interval_end_K"][i][0]
            paths = out["intervals"][i]["paths"]
            self.assertEqual(paths["convection_nodes"], [0, 1])
            self.assertAlmostEqual(paths["convection_J"][1], .6*h*(t-300))
            self.assertAlmostEqual(paths["radiation_J"][0], .6*.9*SIGMA*(t**4-280**4))
            self.assertAlmostEqual(paths["environment_J"][1], 60*2*(cell-t))
            self.assertLess(max(map(abs, paths["imbalance_J"])), 1e-8)

    def test_inputs(self):
        good = dict(emissivity=.8, surroundings_K=295)
        for change in (dict(emissivity=0), dict(ambient_K=300), dict(temperature_K=300),
                       dict(h_W_m2K=-1, ambient_K=300), dict(surroundings_K=[295])):
            with self.subTest(change=change), self.assertRaises(ValueError):
                solve(case(dict(good, **change)))
        with self.assertRaises(ValueError):
            solve(dict(case(good), times_s=[0, 1], initial_K=[300], capacity_J_K=[1],
                       integrator="exponential"))
