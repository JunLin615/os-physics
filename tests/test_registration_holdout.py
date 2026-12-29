import unittest

import numpy as np

from benchmarks.registration_holdout import audit, score


class RegistrationHoldout(unittest.TestCase):
    def test_only_training_and_markers_determine_predictions(self):
        # Independently form the weighted normal equations on six readings.
        rng = np.random.default_rng(208)
        jac = rng.normal(size=(10, 6))
        p = rng.normal(size=10)
        q2 = p+jac[:, 4]
        step = .1
        delta = step*jac[:, :4].T
        q3 = q2+jac[:, 5]+np.vstack((np.zeros(10), delta, -delta))
        shifts = np.array([.1, -.3, .2, .4])
        calibration = rng.normal(size=6)
        diag = np.diag([1., 1., 1., 1., 0., 0.])
        cov = np.linalg.inv(jac[:6].T @ jac[:6]/.2**2+diag/.05**2)
        x = cov @ (jac[:6].T @ (calibration-p[:6])/.2**2+np.r_[shifts, 0., 0.]/.05**2)
        truth = p[6:]+jac[6:] @ x
        error = np.array([1., -2., 3., 4.])
        rows = score(p, q2, q3, calibration, {"a": truth, "b": truth-error},
                     shifts, step, .2, .05)
        for case in rows.values():
            np.testing.assert_allclose(case["predicted_nrad"], truth)
            np.testing.assert_allclose(case["solution"]["estimate"], x)
            pred = case["solution"]["prediction"]
            np.testing.assert_allclose(pred["next_covariance_nrad2"],
                                       jac[6:] @ cov @ jac[6:].T+.2**2*np.eye(4))
        np.testing.assert_allclose(rows["b"]["solution"]["holdout_error_nrad"], error)
        self.assertAlmostEqual(rows["a"]["solution"]["prediction"]["expected_joint_coverage"], .95)
        self.assertFalse(rows["b"]["solution"]["prediction"]["inside_joint"])

    def test_unresolved_contrasts_and_invalid_scales(self):
        rows = score(np.zeros(10), np.ones(10), np.ones((9, 10)), np.zeros(6),
                     {"grid": np.ones(4)}, np.zeros(4), .1, .2, .05)
        self.assertIsNone(rows["grid"]["solution"])
        for args in (dict(step_mm=1.), dict(modes=0), dict(noise_nrad=np.inf), dict(marker_mm=0)):
            with self.assertRaises(ValueError):
                audit(**args)

    def test_shifted_windows_after_sine_pulse(self):
        from benchmarks.registration_design import readings
        from benchmarks.registration_holdout import TEST_MS
        from benchmarks.pulse_audit import RATE
        # Window after each finite sine. Integrated displacement increases
        # by amplitude/(2*pi) per unit tau after the corresponding period.
        mat = np.zeros((8, 8))
        mat[2:4, 4:6] = np.eye(2)
        mat[:2, 2:4] = np.eye(2)
        mat[-2:, :2] = np.eye(2)
        windows = np.array([[1.4, 1.5], [1.45, 1.51]])
        expected = []
        for shift in TEST_MS:
            times = windows.mean(axis=1)+shift*.001*RATE
            expected.extend([times[0]-0.5, -.5*(times[1]-.625)])
        np.testing.assert_allclose(readings(mat, windows, TEST_MS),
                                   np.array(expected)*1e9/(2*np.pi*.075*RATE**2))
