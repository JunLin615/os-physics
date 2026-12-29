import json
from pathlib import Path
import unittest

import numpy as np
from os_physics import solve


class Oriented(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).resolve().parents[1]/"studies/oriented.json").read_text())

    def test_force_moment(self):
        r = solve(self.case)
        self.assertEqual(r["triangle_indices"], [1, 1, 0])
        self.assertEqual(r["mapped_N"], [1, -6, -4])
        self.assertEqual(r["covered_moment_error_Nm"], [0]*3)
        self.assertEqual(r["mapped_moment_Nm"], [0, 1, -2.25])
        self.assertEqual(r["balance_error_N"], [0]*3)
        self.assertEqual(solve(dict(self.case, max_angle_deg=90))["multiple_indices"], [0])

    def test_missing(self):
        r = solve(dict(self.case, target_normals=[[0, 0, -1]]*3))
        self.assertEqual(r["normal_rejected_indices"], [0, 1, 2])
        self.assertGreater(r["unmapped_norm_sum_N"], 10)
        with self.assertRaises(ValueError):
            solve(dict(self.case, max_angle_deg=None))

    def test_projection_shift(self):
        self.case["points_m"][2][2] = .001
        self.case.update(tolerance_m=.002)
        r = solve(self.case)
        np.testing.assert_allclose(r["covered_moment_error_Nm"], [0, -.001, 0], atol=1e-15)
        del self.case["forces_N"]
        r = solve(dict(self.case, operation="power", power_W=[0, 1, 3], total_W=4))
        np.testing.assert_allclose(r["covered_centroid_shift_m"], [0, 0, -.00075], atol=1e-15)
        self.assertEqual(r["mapped_W"], 4)
        r = solve(dict(self.case, operation="surface", temperature_K=[300, 302, 304, 306]))
        self.assertEqual(r["temperature_K"], [301, 302, 301.5])
