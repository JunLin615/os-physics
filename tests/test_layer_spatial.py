import unittest

import numpy as np

from benchmarks.layer_spatial import face_report, study
from os_physics import mesh


class FaceStudy(unittest.TestCase):
    def test_affine_jump(self):
        grid = mesh.solve(size_m=[.02, .01, .01], shape=[2, 2, 2], frame="plate")
        x = np.array(grid["nodes_m"])
        stress = {}
        for i, cell in enumerate(grid["tetrahedra"]):
            for j, k in enumerate(cell):
                row = np.zeros(6)
                if x[cell, 0].mean() < .01:
                    row[[0, 3, 5]] = [1., x[k, 1]*100, x[k, 2]*200-1]
                stress[f"{i}-{j}"] = row
        result = face_report(grid, stress)
        self.assertAlmostEqual(result["area_m2"], 1e-4)
        np.testing.assert_allclose(result["rms_Pa"], np.sqrt([1., 1/3, 1/3]))
        np.testing.assert_allclose(result["max_Pa"], [1.]*3)
        self.assertEqual(len(result["jumps_Pa"]["center"]), 6)
        for row in result["jumps_Pa"]["center"]:
            np.testing.assert_allclose(row, [1., .5, 0.], atol=1e-14)

    def test_axial_split(self):
        row = study(4, 1, True)
        self.assertLess(max(row["stress_error_Pa"]), 1e-5)
        np.testing.assert_allclose(row["interface_N"], [[350, 0, 0], [-350, 0, 0]],
                                   rtol=0, atol=1e-9)
        self.assertTrue(3e5 < row["rms_Pa"][0] < 5e5)
        self.assertGreater(row["max_Pa"][0], 1e6)
