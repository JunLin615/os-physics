import unittest

import numpy as np

from benchmarks.base_probes import request
from benchmarks.base_probe_wave_side import line_request, study
from os_physics.base_probe_line import line_probe
from os_physics.project import run


class Line(unittest.TestCase):
    def test_shared_edge_gap_and_ambiguity(self):
        nodes = [[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [1., 1., 0.]]
        faces = [[0, 1, 2], [2, 1, 3]]
        normal = [0., 0., 1.]
        row = line_probe(nodes[1:3], normal, 0., nodes, faces)
        self.assertEqual(row["coverage"]["pieces"][0]["triangles"], [0, 1])
        self.assertEqual(row["candidates"][0]["weights"], [.5, .5])
        segment = [nodes[0], nodes[3]]
        row = line_probe(segment, normal, 0., nodes, faces)
        np.testing.assert_allclose(row["candidates"][0]["weights"], [.25]*4)
        row = line_probe(segment, normal, 0., nodes, faces[:1])
        self.assertEqual(row["candidates"], [])
        self.assertEqual(row["coverage"]["missing"], [[.5, 1.]])
        row = line_probe(segment, normal, 0., nodes*2, faces+[[4, 5, 6]])
        self.assertEqual(row["candidates"], [])
        self.assertEqual(row["coverage"]["ambiguous"], [[0., .5]])

    def test_modal_tail_lag_and_log(self):
        data = request()
        data["count"] = 2
        p = data["relative_probes"]["side"]
        p.update(point_m=[.25, 0., .5], tail_correction=True, window_bounds=True,
                 readout=dict(tau_s=.001, initial_m=1.e-6, lag_bounds=True))
        line = dict(p, line_m=[[.125, 0., .5], [.375, 0., .5]], normal=[0., 1., 0.])
        data["relative_probes"]["line"] = line
        with self.assertRaises(ValueError):
            run(data, "base_history")
        del line["point_m"]
        rows = run(data, "base_history")["relative_probes"]
        a, b = [rows[name]["candidates"][0] for name in ("line", "side")]
        for field in ("predicted_m", "predicted_minus_log_m", "unfiltered_m"):
            np.testing.assert_allclose(a[field], b[field], atol=1.e-18, rtol=0.)
        for field in ("truncation", "window_bounds", "lag_bounds"):
            self.assertEqual(a[field], b[field])
        for normal in ([0., 0., 0.], [1., 0., 0.]):
            line["normal"] = normal
            with self.assertRaises(ValueError):
                run(data, "base_history")

    def test_damped_strips_vs_direct(self):
        probes = run(line_request(3), "base_history")["relative_probes"]
        readings = {k: np.array(v["candidates"][0]["predicted_m"]) for k, v in probes.items()}
        direct = study(3)
        for name in ("narrow", "broad"):
            np.testing.assert_allclose(readings["active"]-readings[name], direct[name+"_m"],
                                       rtol=0., atol=1.e-16)
