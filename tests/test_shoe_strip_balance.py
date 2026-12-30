import unittest

import numpy as np

from benchmarks.shoe_shear_strip import reference
from benchmarks.shoe_solid import case
from benchmarks.shoe_strip_balance import compare
from os_physics.surface_contact import solve


class StripBalance(unittest.TestCase):
    def test_fixed_reference(self):
        r = compare(level=3, fixed=True)
        self.assertAlmostEqual(r["force_N"][0], -2.5, delta=1e-12)
        np.testing.assert_allclose(r["force_N"][1:], reference(), atol=2e-9, rtol=0.)
        self.assertTrue(r["pair_exceeded"])
        self.assertGreater(r["cap_margin_N"], 0.)

    def test_zero_friction_vs_clipped_newton(self):
        data = case(2, 0, 1, 0.)
        patch, = data["patches"]
        del patch["slope_W_KN"], patch["bath_K"]
        step = dict(rotation_rad=[[1e-4, 0., -1e-4]], support_m=[[-2.1e-6, 0., 0.]])
        h, = solve(data["structure"], [patch], [step], clip_normal=True,
                   tolerance_N=1e-10)["history"]
        row = compare(2, mu=0.)
        np.testing.assert_allclose(row["structure"]["displacement_m"],
                                   h["structure"]["displacement_m"], atol=1e-17, rtol=0.)
        np.testing.assert_allclose(row["force_N"], h["resultants"][0]["force_N"],
                                   atol=1e-9, rtol=0.)

    def test_feedback_and_failure(self):
        a, b = [compare(level=k) for k in (0, 3)]
        self.assertGreater(a["force_N"][0], -2.2)
        self.assertGreater(abs(a["force_N"][2]-b["force_N"][2]), 3e-6)
        for row in (a, b):
            self.assertLess(row["residual_N"][-1], 1e-10)
            self.assertGreater(row["cap_margin_N"], 0.)
            self.assertTrue(row["pair_exceeded"])
        with self.assertRaisesRegex(RuntimeError, "unresolved"):
            compare(iterations=1)
