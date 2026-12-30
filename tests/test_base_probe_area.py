import unittest

import numpy as np

from benchmarks.base_probes import request
from os_physics.base_probe_patch import patch_probe
from os_physics.project import run


class Patch(unittest.TestCase):
    def test_fold_integral_and_winding(self):
        nodes = [[0., 0., 0.], [1., 0., 1.], [0., 1., 1.], [1., 1., 2.]]
        for faces in ([[0, 1, 2], [1, 2, 3]], [[2, 1, 0], [1, 3, 2]]):
            row = patch_probe(nodes[:3], 0., nodes, faces)
            self.assertAlmostEqual(row["coverage"]["area_m2"], np.sqrt(3.))
            np.testing.assert_allclose(row["candidates"][0]["weights"], np.array([1, 2, 2, 1])/6)

    def test_balanced_gap_and_overlap_and_small_gap(self):
        nodes = [[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [1., 1., 0.]]
        row = patch_probe(nodes[:3], 0., nodes*2, [[0, 1, 2], [4, 5, 6]])
        self.assertEqual(row["coverage"]["summed_fraction"], 1.)
        self.assertEqual(row["coverage"]["overlapping_faces"], [[0, 1]])
        self.assertFalse(row["candidates"])
        patch = [nodes[0], [np.nextafter(1., 2.), 0., 0.], nodes[2]]
        row = patch_probe(patch, 0., nodes, [[0, 1, 2], [1, 2, 3]])
        self.assertFalse(row["coverage"]["complete"])

    def test_oblique_projection_and_log(self):
        data = request()
        probe = data["relative_probes"]["side"]
        corners = [[.1, .001, .3], [.3, .001, .3], [.1, .001, .5]]
        area = dict(probe, patch_m=corners, tolerance_m=.001)
        del area["point_m"]
        data["relative_probes"]["patch"] = area
        rows = run(data, "base_history")["relative_probes"]
        left, right = [rows[name]["candidates"][0] for name in ("patch", "side")]
        np.testing.assert_allclose(left["predicted_minus_log_m"], right["predicted_minus_log_m"],
                                   atol=1.e-18, rtol=0.)
        area["patch_m"] = [corners[0]]*3
        with self.assertRaises(ValueError):
            run(data, "base_history")

    def test_bilinear_profile_crossing_diagonal(self):
        nodes = [[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [1., 1., 0.]]
        faces = [[0, 1, 3], [0, 3, 2]]
        for knots in ([0., 1.], [0., .25, .5, 1.]):
            profile = dict(u=knots, v=knots, values=12*np.outer(knots, knots))
            row = patch_probe(nodes[:3], 0., nodes, faces, response_uv=profile)
            w = np.asarray(row["candidates"][0]["weights"])
            self.assertAlmostEqual(w.sum(), 1.)
            self.assertAlmostEqual(w[1]+w[2], 4/15)  # weighted mean of |u-v|
            np.testing.assert_allclose(w @ nodes, [2/3, 2/3, 0.])

    def test_invalid_response(self):
        data = request()
        p = data["relative_probes"]["side"]
        p["response_uv"] = dict(u=[0, 1], v=[0, 1], values=[[1, 1], [0, 1]])
        with self.assertRaises(ValueError):
            run(data, "base_history")
        del p["point_m"]
        p["patch_m"] = [[0., 0., 0.], [.4, 0., 0.], [0., 0., .4]]
        for change in (dict(u=[1, 0]), dict(v=[0, .5]), dict(values=[[1]]),
                       dict(values=[[0, 1], [0, -1]]), dict(values=[[0, 0], [0, 0]])):
            with self.assertRaises(ValueError):
                run(dict(data, relative_probes={"bad": dict(
                    p, response_uv=dict(p["response_uv"], **change))}), "base_history")

    def test_common_and_distinct_clocks(self):
        from unittest.mock import patch
        from os_physics import base_probes

        data = request()
        p = data["relative_probes"]["side"]
        p.update(window_bounds=True, readout=dict(tau_s=.1, initial_m=1.e-6))
        area = dict(p, patch_m=[[0., 0., 0.], [.3, 0., 0.], [0., 0., .4]],
                    readout=dict(tau_s=.1, initial_m=-2.e-6))
        del area["point_m"]
        slow = dict(area, readout=dict(tau_s=.11, initial_m=-2.e-6))
        short = dict(slow, windows_s=[[.002, .006]])
        data["relative_probes"].update(area=area, slow=slow, short=short,
                                      simple=dict(short, window_bounds=False))
        with patch.object(base_probes, "_means", wraps=base_probes._means) as calls:
            readings = run(data, "base_history")["relative_probes"]
            self.assertEqual(calls.call_count, 4)
        for name, spec in data["relative_probes"].items():
            single = run(dict(data, relative_probes={name: spec}), "base_history")
            self.assertEqual(single["relative_probes"][name], readings[name])
