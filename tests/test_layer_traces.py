import unittest

import numpy as np

from benchmarks.layer_traces import case
from os_physics import solve


class Traces(unittest.TestCase):
    def test_neighbors_and_corner(self):
        model = case()
        rows = solve(model)["mechanics"]["stress_traces"]
        self.assertEqual([r["cell"] for r in rows["center"]["sides"]], [3, 4, 6, 7])
        for key, material in (("left", 0), ("right", 1)):
            self.assertEqual({r["material_id"] for r in rows[key]["sides"]}, {material})
        corner = rows["corner"]["sides"]
        self.assertEqual(len(corner), 8)
        axial = [r["stress_Pa"][0] for r in corner if r["material_id"] == 1]
        self.assertGreater(np.ptp(axial), 4e6)
        left, _, right, _ = rows["center"]["sides"]
        self.assertAlmostEqual(left["stress_Pa"][0]-right["stress_Pa"][0],
                               3.199e6, delta=500)

    def test_explicit_replay(self):
        for n in (3, 6):
            model = case(n)
            p = model["stress_traces"]["center"]["point_m"]
            model["stress_points"] = {str(i): dict(point_m=p, cell=i) for i in (3, 4, 6, 7)}
            result = solve(model)["mechanics"]
            for row in result["stress_traces"]["center"]["sides"]:
                explicit = result["stress_points"][str(row["cell"])]
                self.assertEqual(row, dict(explicit, material_id=row["cell"]//6))

    def test_rebind_mechanical_grid(self):
        from os_physics import mesh
        model = case()
        model["target"]["shape"] = [2, 2, 2]
        grid = mesh.solve(**model["target"])
        x = np.array(grid["nodes_m"])
        model["mechanics"].update(
            fixed=[3*i+j for i in grid["node_sets"]["x-"] for j in range(3)],
            material_ids=(x[grid["tetrahedra"], 0].mean(axis=1) > .01).astype(int).tolist(),
            tractions=[[face, [7e6, 0., 0.]] for face in grid["faces"]["x+"]])
        center = solve(model)["mechanics"]["stress_traces"]["center"]["sides"]
        expected = [i for i, cell in enumerate(grid["tetrahedra"])
                    if np.any(np.all(x[cell] == [.01, .005, .005], axis=1))]
        self.assertEqual([row["cell"] for row in center], expected)
        self.assertEqual(len(center), 24)

    def test_bad_locations(self):
        model = case()
        point = model["stress_traces"]["center"]
        for bad in ({}, dict(point, frame="bench"), dict(point, point_m=[0, 1]),
                    dict(point, point_m=[0., np.nan, 0.]), dict(point, cell=0),
                    dict(point, point_m=[-.001, 0., 0.])):
            with self.assertRaises(ValueError):
                solve(dict(model, stress_traces={"site": bad}))
        model.pop("mechanics")
        with self.assertRaisesRegex(ValueError, "requires mechanics"):
            solve(model)
