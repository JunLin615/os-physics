import unittest
from unittest.mock import patch

import numpy as np

from benchmarks.shoe_partner_feedback import thermal_bins
from benchmarks.shoe_partner_trajectory import propagate, study, subdivide
import test_partner_temperature as fixtures


class Propagation(unittest.TestCase):
    @staticmethod
    def capture():
        rows = [dict(shape=[1]*3, yz_m=[], structure=dict(displacement_m=[[t]*3]*8),
                     platen=dict(layers=1, face_m=[[-t]*3]*4)) for t in (0., 1., 0.)]
        legs = [dict(bins=[dict(end_K=[j]*8+[-j]*4) for j in steps])
                for steps in ([1., 2., 3., 4.], [5., 6., 7., 8.])]
        return dict(rows=rows, legs=legs)

    def test_clock(self):
        phases, seed, field = subdivide(self.capture(), 2)
        self.assertEqual(phases, [0., .5, 1., .5, 0.])
        np.testing.assert_array_equal(field[:, 0], [0., 2., 4., 6., 8.])
        np.testing.assert_array_equal(field[:, -1], -field[:, 0])
        self.assertEqual(seed[3]["platen"]["face_m"][0][0], -.5)
        for count in (0, 3, True):
            with self.assertRaises(ValueError):
                study(count=count)

    def test_replay_before_feedback(self):
        calls = []

        def motion(phases, shoe, sheet, seed, tol, rule, alpha):
            calls.append((phases, shoe[:, 0].tolist(), sheet[:, 0].tolist(), tol))
            return [dict(r, residual_N=[0.], iterations=0, force_N=[0.]*3,
                         partner=dict(resident=dict(points=1, entries=0, entry_cap_N=0.)))
                    for r in seed]

        def heat(rows, bins, order, share, projected, duration_s):
            self.assertEqual((len(rows), bins, duration_s), (5, 2, .0005))
            return [dict(bins=[dict(end_K=[1.]*12)]*2, shoe_out_J=0., work_J=0.)]*4

        base = dict(require_balance=True, converged=True, projected=True, bins=4, tolerance_N=1e-10,
                    tolerance_K=1e-10, reentry="reset", alpha_per_K=1e-5, clip_order=4, share=.5)
        module = "benchmarks.shoe_partner_trajectory."
        with patch(module+"_motion", side_effect=motion), patch(module+"thermal_bins", side_effect=heat):
            result = propagate(base, self.capture())
        self.assertTrue(result["converged"])
        self.assertFalse(result["history"][0]["balanced"])
        self.assertEqual(calls[2][1:], ([0., 2., 4., 6., 8.], [0., -2., -4., -6., -8.], 1e-10))
        self.assertEqual(calls[4][1:], ([0., 1., 1., 1., 1.], [0., 1., 1., 1., 1.], 1e-10))

    def test_heat_clock(self):
        fixtures.PressureHeating.setUpClass()
        rows = fixtures.PressureHeating.rows
        with self.assertRaises(ValueError):
            thermal_bins(rows, 2, 4, .5, True, duration_s=0.)
        a, = thermal_bins(rows, 2, 4, .5, True)
        b, = thermal_bins(rows, 2, 4, .5, True, duration_s=.0005)
        self.assertEqual(a["work_J"], b["work_J"])
        self.assertGreater(abs(a["shoe_out_J"]-b["shoe_out_J"]), 1e-10)
        np.testing.assert_allclose(b["residual_J"], 0., atol=1e-15)
