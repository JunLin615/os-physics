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
