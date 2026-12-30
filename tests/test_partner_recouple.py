import unittest
from unittest.mock import patch

import numpy as np

import test_partner_temperature as fixtures
from benchmarks.shoe_partner_feedback import _fixed_residuals, cycle, stroke, thermal_bins
from benchmarks.shoe_partner_recouple import replay, separate
from benchmarks.shoe_partner_temperature import layout


class FrozenFeedback(unittest.TestCase):
    def test_require_balance_and_budget(self):
        # Inject only the residual sequence. A constant output field
        # isolates stopping logic from the expensive mechanical solve.
        def motion(error):
            return [dict(iterations=0, residual_N=[error], force_N=[0., 0., 0.],
                         cap_margin_N=0., structure=dict(displacement_m=[[0.]*3]*8),
                         platen=dict(face_m=[[0.]*3]*4)) for _ in range(3)]

        legs = [dict(shoe_K=[0.]*8, platen_K=[0.]*4, work_J=0., residual_J=[0.],
                     unresolved_cap_N=0., exchange_out_J=[0.]*12)]*2

        def run(require, budget):
            calls = [motion(0.), motion(2e-10), motion(0.), motion(1e-10)]
            with patch("benchmarks.shoe_partner_feedback.stroke", side_effect=calls), \
                    patch("benchmarks.shoe_partner_feedback.thermal", return_value=legs):
                return cycle(iterations=budget, audit=True, require_balance=require)

        legacy = run(False, 2)
        self.assertTrue(legacy["converged"])
        self.assertFalse(legacy["history"][-1]["updated_balanced"])
        short = run(True, 1)
        self.assertFalse(short["converged"])
        self.assertTrue(short["temperature_converged"])
        full = run(True, 2)
        self.assertTrue(full["converged"])
        self.assertEqual([r["updated_balanced"] for r in full["history"]], [False, True])
        with self.assertRaises(ValueError):
            cycle(require_balance=1)

    def test_new_temperature_reopens_force_residual(self):
        def run(rise, seed=None, tol=1e-10):
            return stroke([0.], platen=dict(E_Pa=7e9, sheet_n=1, alpha_per_K=1e-5),
                          path_rise_K=np.full((1, 8), rise),
                          sheet_path_K=np.full((1, 4), rise),
                          initial_motion=seed, tolerance_N=tol)
        cold = run(0.)
        check = run(.001, cold, np.finfo(float).max)
        defect, = _fixed_residuals(cold, check)
        self.assertGreater(defect, 1e-6)
        balanced = run(.001, cold)
        self.assertEqual(defect, balanced[0]["residual_N"][0])
        self.assertLessEqual(balanced[0]["residual_N"][-1], 1e-10)
        with self.assertRaises(ArithmeticError):
            _fixed_residuals(cold, balanced)
        check[0]["platen"]["face_m"][0][0] += 1e-12
        with self.assertRaises(ArithmeticError):
            _fixed_residuals(cold, check)

    def test_two_equal_capacities(self):
        # Each source deposits Q joules on the first body over 1 s.
        # Jump obeys d(T1-T2)/dt = Q - 2 g (T1-T2).
        K = np.zeros((2, 2))
        G = np.array([[1., -1.], [-1., 1.]])
        cold = [(np.array([2., 0.]), G)]
        warm = [(np.array([3., 0.]), 2*G)]
        result = separate(np.ones(2), K, 1, 1., cold, warm)
        for name, Q, g in (("cold", 2., 1.), ("heat", 3., 1.),
                           ("contact", 2., 2.), ("both", 3., 2.)):
            trial = result["cases"][name]
            jump = -Q*np.expm1(-2*g)/(2*g)
            self.assertAlmostEqual(trial["shoe_out_J"], (Q-jump)/2, delta=1e-14)
            np.testing.assert_allclose(trial["storage_J"], [(Q+jump)/2, (Q-jump)/2],
                                       atol=1e-14, rtol=0.)
            self.assertLess(trial["max_bin_residual_J"], 1e-14)
        changes = result["shoe_change_J"]
        self.assertGreater(changes["interaction"], 0.)
        self.assertAlmostEqual(sum(changes[k] for k in ("heat", "contact", "interaction")),
                               changes["both"], delta=1e-14)

    def test_replay_projected_ledger(self):
        fixtures.PressureHeating.setUpClass()
        rows = fixtures.PressureHeating.rows
        bank = []
        leg, = thermal_bins(rows, 3, 4, .6, True, operators=bank)
        x, _, C, K, _ = layout(rows)
        out = replay(C, K, len(x), .001/3, bank, bank)
        for key in ("friction_J", "storage_J", "conduction_out_J", "exchange_out_J"):
            np.testing.assert_allclose(out[key], np.sum([b[key] for b in leg["bins"]], axis=0),
                                       atol=1e-16, rtol=0.)
        self.assertAlmostEqual(out["shoe_out_J"], leg["shoe_out_J"], delta=1e-16)
        self.assertAlmostEqual(sum(out["exchange_out_J"]), 0., delta=1e-16)
        with self.assertRaises(ValueError):
            replay(C, K, len(x), .001/3, bank, bank[1:])
        with self.assertRaises(ValueError):
            cycle(passes=[])
