import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve
from os_physics.transfer import transform


def fixture():
    return json.loads((Path(__file__).resolve().parents[1] / "examples/transfer_frames.json").read_text())


class FrameConversion(unittest.TestCase):
    def test_axis_convention(self):
        case = fixture()
        out = solve(case)
        self.assertEqual(out["frame"], "bench")
        self.assertEqual(out["source"], case["source"])
        self.assertEqual(out["transform"]["transform_source"], case["transform_source"])
        np.testing.assert_allclose(out["points_m"], [[.01, .021, .03], [.01, .02, .03]])
        np.testing.assert_allclose(out["vectors"], [[0, 2e-6, 0], [0, 0, 0]])
        np.testing.assert_allclose(out["stress_Pa"], np.array([[2, 1, 3, -4, 6, -5]])*1e6)
        self.assertEqual(out["vector_unit"], "m")
        original = transform(**out["inverse"], source=out["source"], points_m=out["points_m"],
                             vectors=out["vectors"], vector_unit="m", stress_Pa=out["stress_Pa"])
        self.assertEqual(original["frame"], "sensor")
        for key in ["points_m", "vectors", "stress_Pa"]:
            np.testing.assert_allclose(original[key], case[key], atol=1e-17)

    def test_oblique_traction(self):
        # 3D proper rotation with no axis shared between frames.
        rotation = [[.6, -.64, .48], [.8, .48, -.36], [0, .6, .8]]
        sigma = np.array([[10, 3, 1], [3, 2, -6], [1, -6, 8]])
        normal = np.array([2, -1, 2]) / 3
        base = fixture()
        del base["points_m"]
        out = solve(dict(base, rotation=rotation, vectors=[normal.tolist()], vector_unit="1",
                         stress_Pa=[sigma.tolist()]))
        target = np.array(out["stress_Pa"][0])
        np.testing.assert_allclose(target @ out["vectors"][0], rotation @ (sigma @ normal))
        np.testing.assert_allclose(np.linalg.eigvalsh(target), np.linalg.eigvalsh(sigma))
        np.testing.assert_allclose(np.linalg.norm(out["vectors"][0]), 1.)
        self.assertLess(out["orthogonality_error"], 1e-14)
        undo = transform(**out["inverse"], source="test", stress_Pa=[target])
        np.testing.assert_allclose(undo["stress_Pa"], [sigma])

    def test_absorption_unchanged(self):
        data = fixture()
        data.update(points_m=[[0, 0, 0], [0, -.001, 0]], translation_m=[0, 0, 0])
        out = solve(data)
        path = Path(__file__).resolve().parents[1] / "examples/transfer_photonics.json"
        power = json.loads(path.read_text())
        power.update(points_m=out["points_m"], frame=out["frame"],
                     source=out["source"], metadata={"transform": out["transform"]})
        mapped = solve(power)
        self.assertEqual(mapped["metadata"]["transform"]["frame"], "sensor")
        np.testing.assert_allclose(mapped["nodal_power_W"], [.625, .375, 0])

    def test_diagnostics(self):
        for change in (dict(rotation=np.diag([1, 1, -1]).tolist()),
                       dict(rotation=[[1, .001, 0], [0, 1, 0], [0, 0, 1]]),
                       dict(rotation=[0, 0, 0]), dict(translation_m=[0]),
                       dict(target_frame="sensor"), dict(transform_source=" "),
                       dict(vector_unit=""), dict(vectors=None),
                       dict(stress_Pa=[[[1, 1, 0], [0, 1, 0], [0, 0, 1]]]),
                       dict(stress_Pa=[[0, 0, 0]])):
            with self.subTest(change=change), self.assertRaises(ValueError):
                solve(fixture() | change)
