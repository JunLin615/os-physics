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
        for options in (dict(passes=0), dict(contact_steps=True), dict(tolerance_N=np.inf), dict(tolerance_K=-1.)):
            with self.assertRaises(ValueError):
                study([], **options)

    def test_weighted_assignment_stays_in_common_hull(self):
        from benchmarks.shoe_partner_rebalance import assign
        from benchmarks.shoe_partner_face import piece_range

        pieces = []
        for c, width in (([.5, .3, .2], [.1, .1, 0.]), ([.7, .2, .1], [.01]*3)):
            pieces.append((1, 3., dict(nodes=[0, 1, 3], centre=c, radius=width,
                                       mean=dict(centre=c, radius=[.001]*3))))
        q = assign(pieces, 2, 3)
        self.assertGreaterEqual(q.min(), 0.)
        np.testing.assert_allclose(q.sum(axis=1), [0., 6., 0.])
        weights = np.random.default_rng(17).normal(size=(12, 3, 9))
        a, b = piece_range(pieces, 2, weights, weighted=True).T
        values = (q*weights).sum(axis=(1, 2))
        self.assertTrue(np.all(a-1e-14 <= values))
        self.assertTrue(np.all(values <= b+1e-14))

    def test_weighted_forward_and_reverse(self):
        from benchmarks.shoe_partner_rebalance import weighted_snapshots
        from benchmarks.shoe_partner_return import snapshots

        settings = dict(depth=(2, 2), plane=1, plate_plane=2, bins=2, strip_order=2, cuts_m=())
        rows = motion(.002, "reset")
        old = snapshots(rows, settings)
        T, metric, out, residual, _, _, r = weighted_snapshots(rows, settings)
        self.assertGreater(r["reallocation_J"], 0.)
        self.assertLess(r["bin_defect_J"], 1e-15)
        self.assertLess(residual, 1e-15)
        self.assertGreater(abs(old[0]-T).max(), 1e-10)
        self.assertAlmostEqual(old[-1]["work_J"], T[-1] @ metric.sum(axis=0), delta=1e-15)
        self.assertAlmostEqual(out, r["refined_J"], delta=1e-15)

    def test_common_power(self):
        from benchmarks.shoe_partner_rebalance import pulse, weighted_snapshots
        settings = dict(depth=(2, 2), plane=1, plate_plane=2, bins=2, strip_order=2, cuts_m=())
        rows = motion(.002, "reset")
        a = weighted_snapshots(rows, settings, cap_chord=True)
        for shape in ([1, 1], [0, 0, 2, 2], [2, 0]):
            T, metric, out, residual, _, _, info = weighted_snapshots(
                rows, settings, cap_chord=True, power_ratios=[shape]*4)
            self.assertAlmostEqual(out, info["refined_J"], delta=1e-15)
            self.assertAlmostEqual(T[-1] @ metric.sum(axis=0), a[-1]["work_J"], delta=1e-15)
            if shape[0] == 1:
                np.testing.assert_array_equal(T, a[0])
            else:
                self.assertGreater(abs(T-a[0]).max(), 1e-9)
        bank = dict(source=np.eye(2), dt=1., contact=np.eye(2))
        shaped = pulse(bank, [[2, 2, 0, 0], [0, 0, 2, 2]])
        self.assertEqual(shaped["dt"], .5)
        np.testing.assert_array_equal(shaped["source"], [[1, 0], [0, 0], [0, 0], [0, 1]])
        for ratios in ([[1]], [[0], [1]], [[-1, 3]]*2, [[True]]*2, [[np.nan]]*2):
            with self.assertRaises(ValueError):
                pulse(bank, ratios)

    def test_grouped_motion_heat(self):
        from benchmarks.shoe_partner_rebalance import pulse, weighted_snapshots

        bank = dict(source=np.array([[.5], [.5]]), dt=.1, contact=np.array([[1.], [4.]]))
        out = pulse(bank, [[0., 0., 2., 2.]], 2)
        np.testing.assert_array_equal(out["source"], [[0.], [1.]])
        np.testing.assert_array_equal(out["contact"], bank["contact"])
        self.assertEqual(out["dt"], .1)
        with self.assertRaises(ValueError):
            pulse(bank, [[0., 1., 2.]], 2)
        settings = dict(depth=(2, 2), plane=1, plate_plane=2, bins=2, strip_order=2, cuts_m=())
        rows = motion(.002, "reset")
        for shape in (None, [[0., 2.]]*4):
            T, metric, exchange, residual, _, _, info = weighted_snapshots(
                rows, settings, cap_chord=True, power_ratios=shape, contact_steps=2)
            self.assertEqual(len(T), len(rows))
            self.assertLess(residual, 1e-15)
            self.assertAlmostEqual(T[-1] @ metric.sum(axis=0), info["work_J"], delta=1e-15)
            self.assertAlmostEqual(exchange, info["refined_J"], delta=1e-15)
            if shape is None:
                uniform = T
            else:
                self.assertGreater(abs(T-uniform).max(), 1e-9)

    def test_timed_segments(self):
        from benchmarks.shoe_partner_rebalance import weighted_snapshots
        settings = dict(depth=(2, 2), plane=1, plate_plane=2, bins=2,
                        allocation=2, strip_order=2, cuts_m=())
        rows = motion(.002, "reset")
        for steps in (1, 2):
            T, C, out, residual, _, _, info = weighted_snapshots(
                rows, settings, contact_steps=steps, segment_pulses=True)
            self.assertEqual(len(T), len(rows))
            self.assertGreater(info["pieces"], 0)
            self.assertLess(residual, 1e-15)
            self.assertAlmostEqual(T[-1] @ C.sum(axis=0), info["work_J"], delta=1e-15)
            self.assertAlmostEqual(out, info["shoe_balance_J"], delta=1e-15)
        with self.assertRaises(ValueError):
            study([], weighted=True, segment_pulses=True, contact_steps=3, allocation=4)
