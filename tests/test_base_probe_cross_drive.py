import unittest

import numpy as np

from benchmarks.base_probe_anisotropy import study as nominal
from benchmarks.base_probe_cross_drive import study
from benchmarks.base_probe_ritz import assemble, problem
from benchmarks.base_sync import _propagate


class CrossDrive(unittest.TestCase):
    def test_split_and_witness(self):
        result = study(2, angle_deg=90.)
        row = result["trials"][1]
        errors = np.array(row["reduced_minus_full_m"])
        np.testing.assert_allclose(errors[:, 1, 0], nominal(2, angle_deg=90.)["reduced_minus_full_m"],
                                   atol=1e-16, rtol=0.)
        self.assertLess(np.max(abs(errors[:, :, 0])), 1e-8)
        self.assertGreater(errors[0, 0, 1], 2e-7)
        coeff = row["drive_coefficients"]
        self.assertAlmostEqual(np.linalg.norm(coeff), 1.)
        self.assertAlmostEqual(np.linalg.norm(errors[row["window_index"]] @ coeff),
                               row["worst_m"], delta=1e-20)

    def test_independent_transverse_assembly(self):
        result = study(2, modulus_Pa=0., limit_m=0.)
        self.assertIn("unresolved", result["trials"][1])
        rows = {row["count"]: row for row in result["trials"]}
        self.assertEqual(rows[result["all_later_admissible_pass_from"]]["worst_m"], 0.)
        # Quadrature mass load for rigid y translation, piecewise exponential.

        _, _, load = assemble(2)
        meta, square, read, _, _, decay, tau, modes = problem(
            2, (.07, .09, .05, .07), (0., 0.), return_modes=True)
        patch = np.linalg.solve(modes.T, read).reshape(3, -1)
        side = patch[[0, 2, 1]].ravel() @ modes
        force = -np.outer([0., 1., 0., 0.], load[:, 1] @ modes)
        windows = np.asarray(meta["windows_s"])
        area = _propagate(square, side, force, [0., .004, .013, .030], windows.ravel(),
                          decay, tau, False, integrate=True)
        direct = (np.diff(area.reshape(2, 2))/np.diff(windows))[:, 0]
        np.testing.assert_allclose(direct, np.array(result["full_m"])[:, 0, 1], rtol=0., atol=1e-16)
