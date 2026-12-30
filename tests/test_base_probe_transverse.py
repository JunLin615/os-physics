import unittest

import numpy as np

from benchmarks.base_probe_cut import study
from benchmarks.base_probe_ritz import problem
from benchmarks.base_sync import _propagate


class Transverse(unittest.TestCase):
    def test_frozen_direct_propagation(self):
        fit = study(2, transverse=True)["joint_windows"]
        held = fit["transverse"]
        meta, square, read, force, times, decay, tau, modes = problem(
            2, (.07, .09, .05, .07), (0., 0.), return_modes=True)
        # Recover the patch functional in physical coordinates, swap y and z.
        patch = np.linalg.solve(modes.T, read).reshape(3, -1)
        side = patch[[0, 2, 1]].ravel() @ modes
        windows = np.asarray(meta["windows_s"])
        angle = fit["basis_angle_rad"]
        v = np.array([np.cos(angle), np.sin(angle)])
        side[7] = side[7:9] @ v
        force[:, 7] = force[:, 7:9] @ v
        area = _propagate(square[:8], side[:8], force[:, :8], times, windows.ravel(),
                          decay[:8], tau, False, integrate=True)
        reduced = (np.diff(area.reshape(2, 2))/np.diff(windows))[:, 0]
        np.testing.assert_allclose(reduced-held["full_m"][:2], held["frozen_errors_m"][:2],
                                   rtol=0., atol=1e-16)

    def test_distinct_holdout_and_refit(self):
        fit = study(2, transverse=True)["joint_windows"]
        held = fit["transverse"]
        self.assertGreater(held["refit"]["min_max_abs_m"], fit["min_max_abs_m"])
        self.assertLess(held["refit"]["min_max_abs_m"], 1e-8)
        lo, hi = held["ranges_m"][1]
        self.assertLess(lo, -1e-8)
        self.assertGreater(hi, 1e-8)
        self.assertIsNone(study(2, limit=1.e-10, transverse=True)["joint_windows"]["transverse"]["ranges_m"])
