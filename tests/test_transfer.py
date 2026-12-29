import json
from pathlib import Path
import unittest

import numpy as np

from os_physics.transfer import solve


def example(name):
    path = Path(__file__).resolve().parents[1] / "examples" / f"transfer_{name}.json"
    data = json.loads(path.read_text())
    del data["kind"]
    return data


class TransferTests(unittest.TestCase):
    def test_first_moment(self):
        data = example("power")
        out = solve(**data)
        np.testing.assert_allclose(out["nodal_power_W"], [2, 1, 2])
        np.testing.assert_allclose(np.dot(out["nodal_power_W"], data["nodes_m"]),
                                   np.dot(data["power_W"], data["points_m"]))
        self.assertEqual(out["uncovered_indices"], [])

    def test_shared_edge_and_uncovered(self):
        data = example("power")
        data["nodes_m"].append([0.1, 0.1, 0])
        data["triangles"].append([1, 2, 3])
        data.update(points_m=[[0.05, 0.05, 1e-10], [0, 0, 1], [-1, 0, 0]],
                    power_W=[3, 1, 1])
        out = solve(**data)
        np.testing.assert_allclose(out["nodal_power_W"], [0, 1.5, 1.5, 0])
        self.assertEqual(out["uncovered_indices"], [1, 2])
        self.assertEqual(out["unmapped_W"], 2)
        self.assertAlmostEqual(out["balance_error_W"], 0)
        self.assertAlmostEqual(out["max_distance_m"], 1e-10, delta=1e-14)

    def test_invalid(self):
        for change in (dict(triangles=[[0, 0, 2]]), dict(mesh_frame="other"),
                       dict(power_W=[-1, 6]), dict(total_W=4)):
            with self.assertRaises(ValueError):
                solve(**(example("power") | change))

    def test_saddle(self):
        out = solve(**example("pose"))
        self.assertAlmostEqual(out["rms_m"], 1e-6, delta=1e-14)
        np.testing.assert_allclose(out["relative"]["translation_m"], [0, 0, 1e-6], atol=1e-14)

    def test_common_rotation(self):
        x = np.array([[0., 0., 0.], [1, 0, 0], [0, 1, 0], [0, 0, 1]])
        r = np.array([[0., -1., 0.], [1, 0, 0], [0, 0, 1]])
        shift = [1., 2., 3.]
        d = x @ r.T + shift - x
        out = solve(operation="pose", source="synthetic", frame="bench",
                    points_m=x, displacement_m=d + [0, 0.1, 0],
                    datum=dict(points_m=x, displacement_m=d))
        np.testing.assert_allclose(out["rotation"], r, atol=1e-14)
        np.testing.assert_allclose(out["relative"]["rotation"], np.eye(3), atol=1e-14)
        np.testing.assert_allclose(out["relative"]["translation_m"], [0.1, 0, 0], atol=1e-14)
        self.assertLess(out["rms_m"], 1e-14)

    def test_collinear(self):
        with self.assertRaises(ValueError):
            solve(operation="pose", source="synthetic", frame="bench",
                  points_m=np.eye(3) * 0, displacement_m=np.eye(3))
