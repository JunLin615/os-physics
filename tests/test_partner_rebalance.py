import unittest
from unittest.mock import patch

import numpy as np

from benchmarks.shoe_partner_rebalance import study
from benchmarks.shoe_partner_square import motion


class Rebalance(unittest.TestCase):
    def test_heat_update_requires_new_force_audit(self):
        # Use a prescribed moving square for the thermal operations. A mock
        # correction keeps its motion fixed but forces the first audit to fail.
        rows = motion(.002, "reset")
        for r, f in zip(rows, [-1., 1., -1.]):
            r.update(rock_rad=f*2e-5, platen=dict(E_Pa=7e9, face_m=[], rotation_rad=[0.]*3),
                     structure=dict(displacement_m=[]), force_N=[0.]*3, pair_exceeded=True)
        calls = []

        def mechanics(phase, shoe, sheet, path, tol, rule, alpha, *, cell_path_K):
            self.assertEqual(cell_path_K.shape, (3, 12))
            self.assertGreater(cell_path_K.max(), 0.)
            frozen = tol == np.finfo(float).max
            calls.append(frozen)
            return [dict(r, iterations=0 if frozen else 1,
                         residual_N=[1e-8 if len(calls) == 3 else 0.]) for r in path]

        with patch("benchmarks.shoe_partner_rebalance._motion", side_effect=mechanics):
            r = study(rows, depth=(1, 1), plane=1, plate_plane=1, bins=1, strip_order=2,
                      cuts_m=(), passes=3)
        self.assertEqual(calls, [True, False, True, False, True])
        self.assertTrue(r["converged"])
        a, b = r["history"]
        self.assertFalse(a["balanced"])
        self.assertEqual(a["update_K"], 0.)
        self.assertLess(abs(b["storage_error_J"]), 1e-15)
        self.assertLess(abs(b["reverse_difference_J"]), 1e-15)

    def test_invalid_controls(self):
        for options in (dict(passes=0), dict(tolerance_N=np.inf), dict(tolerance_K=-1.)):
            with self.assertRaises(ValueError):
                study([], **options)
