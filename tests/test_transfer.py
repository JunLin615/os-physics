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

    def test_photonics_contract(self):
        data = example("photonics")
        out = solve(**data)
        np.testing.assert_allclose(out["nodal_power_W"], [.625, .375, 0])
        self.assertEqual(out["max_distance_m"], 0)
        self.assertEqual(out["uncovered_indices"], [])
        self.assertEqual(out["balance_error_W"], 0)
        self.assertEqual(out["mapped_W"], 1)
        centroid = np.average(data["nodes_m"], axis=0, weights=out["nodal_power_W"])
        np.testing.assert_allclose(centroid, [.00075, 0, 0])

    def test_surface(self):
        data = example("surface")
        out = solve(**data)
        self.assertEqual(out["covered_indices"], list(range(5)))
        self.assertEqual(out["uncovered_indices"], [5])
        xy = np.array(data["points_m"][:5])
        np.testing.assert_allclose(out["temperature_K"], 300 + xy @ [2, 4, 0])
        pose = out["pose"]
        np.testing.assert_allclose(pose["sag_m"], [-5e-7] * 4 + [2e-6])
        self.assertAlmostEqual(pose["sag_rms_m"], 1e-6, delta=1e-14)
        self.assertAlmostEqual(pose["sag_pv_m"], 2.5e-6, delta=1e-14)
        data["normals"] = [[0, 0, -1]] * 6
        np.testing.assert_allclose(solve(**data)["pose"]["sag_m"], -np.array(pose["sag_m"]))

    def test_surface_sparse(self):
        data = example("surface")
        data["points_m"] = [[0.5, .5, 0], [1.1, 0, 0]]
        out = solve(**data)
        self.assertIn("pose_error", out)
        np.testing.assert_allclose(out["temperature_K"], [303])
        data["points_m"] = [[2, 0, 0]]
        self.assertEqual(solve(**data)["temperature_K"], [])
        data["points_m"] = [[0, 0, 0], [.5, 0, 0], [1, 0, 0]]
        self.assertIn("pose_error", solve(**data))
        del data["displacement_m"]
        self.assertNotIn("pose", solve(**data))
        with self.assertRaises(ValueError):
            solve(**dict(data, temperature_K=[-1]*5))
        with self.assertRaises(ValueError):
            solve(**dict(data, normals=[[1, 1, 0]]*3))

    def test_projection_adjoint(self):
        # Sampling and distribution obey the transpose identity.
        data = example("surface")
        power = np.arange(1., 7.)
        loads = solve(**{k: v for k, v in data.items()
                         if k not in ("temperature_K", "displacement_m", "operation")},
                      operation="power", power_W=power, total_W=power.sum())
        out = solve(**data)
        np.testing.assert_allclose(power[out["covered_indices"]] @ out["displacement_m"],
                                   np.dot(loads["nodal_power_W"], data["displacement_m"]))

    def test_quadratic_surface(self):
        data = example("quadratic")
        out = solve(**data)
        self.assertEqual(out["displacement_order"], 2)
        pose = out["pose"]
        np.testing.assert_allclose(pose["sag_m"], [-5e-8]*4 + [2e-7])
        self.assertAlmostEqual(pose["sag_rms_m"], 1e-7, delta=1e-15)
        self.assertAlmostEqual(pose["sag_pv_m"], 2.5e-7, delta=1e-15)
        np.testing.assert_allclose(out["temperature_K"], [302, 303.5, 304, 302.5, 303])
        # Both neighbouring triangles recover the same quadratic on the diagonal.
        for face in data["triangles"]:
            diag = solve(**dict(data, triangles=[face], points_m=[[.0025, .0025, 0]]))
            np.testing.assert_allclose(diag["displacement_m"], [[0, 0, 1.5e-6]])

    def test_quadratic_validation(self):
        data = example("quadratic")
        outside = solve(**dict(data, points_m=[[1, 1, 0]]))
        self.assertEqual(outside["displacement_m"], [])
        for change in (dict(mid_edges=None), dict(mid_displacement_m=None),
                       dict(displacement_m=None), dict(mid_edges=[[0, 1]]*5),
                       dict(mid_edges=data["mid_edges"][:-1] + [[1, 3]]),
                       dict(mid_edges=data["mid_edges"][:-1] + [[1, 4]])):
            with self.assertRaises(ValueError):
                solve(**(data | change))

    def test_solid_gradient_surface(self):
        from os_physics import solve as run
        path = Path(__file__).resolve().parents[1] / "examples/solid.json"
        case = json.loads(path.read_text())
        # Free expansion with temperature rise g*z. Symmetry at x=0 and y=0
        # plus a z datum at the origin permits exact quadratic curvature.
        case.update(order=2, fixed=[0, 1, 2, 4, 6, 9, 10], delta_K=[0, 0, 0, 10])
        fields = run(case)
        points = [[.003, 0, .002], [.001, 0, .004], [.005, 0, .001]]
        out = run(dict(kind="transfer", operation="surface", frame="bench", source="computed",
                       mesh_frame=fields["frame"], nodes_m=case["nodes_m"], triangles=[[0, 1, 3]],
                       points_m=points, **{k: fields[k] for k in
                                           ("displacement_m", "mid_edges", "mid_displacement_m")}))
        x, y, z = np.array(points).T
        expected = 2e-5*1000*np.column_stack((x*z, y*z, (z*z-x*x-y*y)/2))
        np.testing.assert_allclose(out["displacement_m"], expected, atol=1e-16, rtol=0)
