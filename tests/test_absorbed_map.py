import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve


def fixture():
    return json.loads((Path(__file__).parents[1]/"examples/thermal-absorbed.json").read_text())


class FaceMaps(unittest.TestCase):
    def test_moving_source_sign_and_balance(self):
        out = solve(fixture())
        face = out["surface_exchange"]["z+"]
        self.assertEqual(face["nodes"], [0, 2, 4, 1, 3, 5])
        np.testing.assert_allclose(face["absorption"]["integrated_W"], [.12, .12, 0])
        self.assertEqual(face["absorbed_W"], [0]*6)
        for step, expected in enumerate(([.2, .04, 0, 0, 0, 0], [0, 0, 0, 0, .04, .2], [0]*6)):
            interval = out["intervals"][step]
            paths = interval["paths"]
            np.testing.assert_allclose(paths["input_J"], expected)
            np.testing.assert_allclose(paths["absorbed_J"]["z+"], np.array(expected)[face["nodes"]])
            self.assertAlmostEqual(interval["input_J"], sum(expected))
            self.assertLess(abs(interval["imbalance_J"]), 1e-9)
            for i, node in enumerate(face["nodes"]):
                # Per patch half-cell conductance is 0.2 W/K.
                ts = face["interval_end_K"][step][i]
                tc = out["history_K"][step+1][node]
                self.assertAlmostEqual(.4*(ts-tc), expected[node]-paths["environment_J"][node])

    def test_steady_surface_absorbs_all_external_heat(self):
        # No rear loss. At steady state all power escapes on the illuminated
        # side, so this single cell has zero temperature drop to the surface.
        flux = 10*20+.8*5.670374419e-8*(320**4-290**4)
        source = dict(frame="local", source="synthetic", axes="zy",
                      flux_W_m2=[[flux]], total_W=flux)
        face = dict(emissivity=.8, surroundings_K=290, h_W_m2K=10, ambient_K=300,
                    absorption=source)
        grid = dict(shape=[1, 1, 1], spacing_m=[.1, 1., 1.], k_W_mK=1., faces={"x-": face})
        out = solve(dict(kind="thermal", grid=grid))
        self.assertAlmostEqual(out["temperature_K"][0], 320)
        self.assertAlmostEqual(out["surface_exchange"]["x-"]["temperature_K"][0], 320)
        self.assertAlmostEqual(out["environment_W"][0], flux)

    def test_both_sides_static_map_extra_power_and_discrepancy(self):
        data = fixture()
        faces = data["grid"]["faces"]
        spec = faces["z+"]["absorption"]
        spec.update(axes="xy", flux_W_m2=[[100, 0, 0], [0, 0, 0]], total_W=.011)
        del spec["max_abs_error_W"]
        faces["z-"] = faces["z+"]
        data["extra_power_W"] = [[.1, 0, 0, 0, 0, 0]]*3
        out = solve(data)
        for row in out["intervals"]:
            self.assertAlmostEqual(row["input_J"], .24)
        for report in out["surface_exchange"].values():
            self.assertAlmostEqual(report["absorption"]["difference_W"][0], -.001)
        del data["extra_power_W"]
        for row in solve(data)["intervals"]:
            self.assertAlmostEqual(row["input_J"], .04)

    def test_invalid_maps(self):
        for patch in (dict(axes="xz"), dict(frame="bench"), dict(source=""),
                      dict(flux_W_m2=[[0, 0, 0], [0, 0, 0]]),
                      dict(flux_W_m2=[[0, -1], [0, 0], [0, 0]]),
                      dict(total_W=[.12, .12]), dict(total_W=.5), dict(max_abs_error_W=-1)):
            data = fixture()
            data["grid"]["faces"]["z+"]["absorption"].update(patch)
            with self.subTest(patch=patch), self.assertRaises(ValueError):
                solve(data)
