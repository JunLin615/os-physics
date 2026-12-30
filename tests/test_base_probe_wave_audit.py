from fractions import Fraction as Q
import unittest

import numpy as np

from benchmarks.base_probe_wave_audit import geometry, norm_upper, study, support
from benchmarks.base_probe_wave_direct import direct
from benchmarks.base_probe_wave_drag import SIZE
from benchmarks.base_probe_wave_locus import tip
from os_physics.mesh import solve as mesh


class ExactArea(unittest.TestCase):
    def test_rectangle_support(self):
        for mirror in ("", "y", "xyz"):
            grid = mesh([4, 2, 2], list(SIZE), "bench", mirror_axes=mirror)
            areas, points, weights = geometry(grid)
            self.assertEqual(sum(areas), 1)
            self.assertTrue(all(x == 1 for x in weights.sum(1)))
            # Cap two fills the left half, so the mean y offset is -12 mm.
            field = points[:, :, 0].ravel()
            value = support(field, areas, 2)
            self.assertIsInstance(value, Q)
            self.assertLessEqual(value, -12)
            self.assertGreater(value, -12-Q(1, 10**12))

    def test_norm_rounding(self):
        v = [Q(1, 3), Q(-2, 3)]
        self.assertGreaterEqual(norm_upper(v)**2, Q(5, 9))
        self.assertLess((norm_upper(v)-Q(1, 10**24))**2, Q(5, 9))

    def test_mirrored_direct_against_modes(self):
        _, _, modes = tip(4, 2, "xyz")
        readings, _, _ = direct(4, 2, mirror="xyz")
        np.testing.assert_allclose(readings, modes, atol=1.e-16, rtol=0.)
        result = study(n=4, mirror="xyz", cells=2, divisions=2)
        self.assertTrue(result["above_10_nm"])

    def test_two_face_meshes_share_one_aperture(self):
        from benchmarks.base_probe_wave_audit import joint, overlay
        from benchmarks.base_probe_crossmesh import replay

        meshes = [(3, 2, ""), (2, 4, "yz")]
        grids = [mesh([n, k, k], list(SIZE), "bench", mirror_axes=m) for n, k, m in meshes]
        areas, points, maps = overlay(grids)
        self.assertEqual(sum(areas), 1)
        for grid, w in zip(grids, maps, strict=True):
            coords = [[Q(y)*1000-103, Q(z)*1000-81] for i in grid["node_sets"]["x+"]
                      for _, y, z in [grid["nodes_m"][i]]]
            np.testing.assert_array_equal(w @ np.array(coords, object), points.reshape(-1, 2))
        result = joint(meshes, cells=1, divisions=1)
        np.testing.assert_allclose(replay(result), result["witness_peaks_nm"], atol=1.e-5, rtol=0.)
