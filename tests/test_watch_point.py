import json
import unittest

import numpy as np

from benchmarks.shoe_history import request
from os_physics.stop_starts import compare


class Point(unittest.TestCase):
    def test_interpolation(self):
        data = request(5.04)
        del data["watch_node"]
        data.update(watch_point=dict(point_m=[.02, .0049, .0037], tolerance_m=1e-10))
        data["model"]["times_s"] = [0., .5, 1.]
        data["model"]["stop_feedback"]["bath_K"] = [290., 320.]
        r = compare(**data)
        json.dumps(r, allow_nan=False)
        level = r["levels"][0]
        np.testing.assert_allclose(level["weights"], [.02, .61, .37], atol=1e-14)
        self.assertAlmostEqual(level["attempts"][0]["trials"][0]["start_Pa"], 464168.83, places=2)
        self.assertEqual([e["entering"] for e in level["events"]], [False, True])
        self.assertEqual(r["changes"][0]["events"]["status"], "paired")

    def test_location_checks(self):
        data = request()
        data.update(watch_point=dict(point_m=[.021, .0049, .0037], tolerance_m=1e-10))
        with self.assertRaisesRegex(ValueError, "choose"):
            compare(**data)
        del data["watch_node"]
        with self.assertRaisesRegex(ValueError, "outside"):
            compare(**data)

    def test_parallel_candidates(self):
        from os_physics.stop_starts import _location
        mesh = dict(nodes_m=[[x,y,z] for x in (0., .001)
                             for y,z in ((0,0),(1,0),(0,1))],
                    stops=[dict(clip_P1=True, faces=[[0,1,2],[3,4,5]])])
        point = dict(point_m=[.0001,.3,.2], tolerance_m=.002)
        first = _location(mesh, 0, None, point)
        self.assertEqual(first["vertices"], [0,1,2])
        self.assertEqual(len(first["projection"]["candidates"]), 2)
        second = _location(mesh, 0, None, dict(point, triangle_index=1))
        report = second["projection"]
        self.assertEqual(report["triangle_indices"], [1])
        self.assertEqual(report["nearest_triangle_index"], 0)
        self.assertAlmostEqual(report["max_distance_m"], .0009)
        self.assertEqual(second["vertices"], [3,4,5])
        np.testing.assert_allclose(second["weights"], [.5,.3,.2])
        for index in (-1, True, 1, 2):
            with self.assertRaisesRegex(ValueError, "eligible"):
                _location(mesh, 0, None, dict(point, triangle_index=index, tolerance_m=.0002))

    def test_shared_edge(self):
        data = request()
        del data["watch_node"]
        data["watch_point"] = dict(point_m=[.02,.005,.0037], tolerance_m=1e-10)
        run = compare(**data)["levels"][0]
        candidates = run["projection"]["candidates"]
        self.assertEqual(len(candidates), 2)
        for r in candidates:
            self.assertEqual({v for v,w in zip(r["vertices"],r["weights"]) if w > 1e-12},
                             {5,14})
