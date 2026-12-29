import unittest
import numpy as np

from benchmarks.registration_design import compare, design


class RegistrationDesign(unittest.TestCase):
    def test_independent_normal_equations(self):
        jac = np.random.default_rng(29).normal(size=(8, 5))
        injected = np.array([.3, -.4, .2, .45, 1.])
        noise, marker = .2, .05
        nominal = np.array([26., 26., 0., 0.])
        results = compare(jac, jac @ injected, nominal, injected[:4], noise, marker)
        self.assertEqual(results["combined"]["center_width"]["rank"], 4)
        self.assertIsNone(results["separate"]["center"]["solution"])
        self.assertEqual(results["separate"]["center_width"]["rank"], 5)
        for key, indices in (("all", [0, 1, 2, 3]), ("center", [2, 3]), ("width", [1])):
            solution = results["three_times"][key]["solution"]
            self.assertTrue(solution["inside_face"])
            np.testing.assert_allclose(solution["estimate"], injected)
            information = jac[:6].T @ jac[:6]/noise**2
            information[indices, indices] += 1/marker**2
            covariance = np.linalg.inv(information)
            np.testing.assert_allclose(np.square(solution["std"]), np.diag(covariance))
            np.testing.assert_allclose(np.square(solution["holdout_fit_std_nrad"]),
                                       np.diag(jac[6:] @ covariance @ jac[6:].T))

    def test_full_rank_outside_patch(self):
        jac = np.vstack((np.eye(5), np.eye(3, 5)))
        injected = np.array([0., 0., 0., 5., 1.])
        nominal = np.array([26., 26., 0., 0.])
        result = compare(jac, jac @ injected, nominal, injected[:4], .2, .05)
        fit = result["three_times"]["none"]["solution"]
        self.assertFalse(fit["inside_face"])
        np.testing.assert_allclose(fit["holdout_error_nrad"], 0., atol=1.e-12)
        with self.assertRaises(ValueError):
            design(noise_nrad=0.)

    def test_joint_bands_against_independent_draws(self):
        from benchmarks.coverage_check import check
        from benchmarks.registration_design import prediction
        gain = np.array([[.2, .1], [.1, .2]])
        row = prediction(np.zeros(2), np.zeros(2), gain, .15, .95)
        self.assertAlmostEqual(row["expected_joint_coverage"], .95)
        self.assertAlmostEqual(row["joint_threshold"], -2*np.log(.05))
        np.testing.assert_allclose(row["next_covariance_nrad2"], [[.0725, .04], [.04, .0725]])
        self.assertGreater(row["next_intervals_nrad"][0][1], row["mean_intervals_nrad"][0][1])
        jac = np.random.default_rng(14).normal(size=(8, 5))
        injected = np.array([.3, -.4, .2, .45, 1.])
        delta = jac @ injected
        delta[6:] += [.5, -.15]
        nominal = np.array([26., 26., 0., 0.])
        data = dict(jacobian_nrad=jac.tolist(), injected=injected.tolist(), synthetic_change_nrad=delta,
                    level=.9, noise_nrad=.2, marker_mm=.05,
                    cases=compare(jac, delta, nominal, injected[:4], .2, .05, .9))
        for item in check(data, draws=15000)["cases"].values():
            self.assertLess(abs(item["simulated"]-item["expected"]), 5*item["sampling_std"])
        with self.assertRaises(ValueError):
            design(level=1.)

    def test_signed_bias_and_noise_attribution(self):
        from benchmarks.registration_bias import budget
        # Only the first five training readings carry signal. The holdout
        # repeats the contrast and the first geometric column respectively.
        jac = np.vstack((np.eye(5), np.zeros(5), np.eye(5)[[4, 0]]))
        shifts = np.array([.1, .2, .3, .4])
        motion = jac[:, :4] @ shifts
        motion[6] += .5
        p = np.array([np.zeros(8), motion])
        calibration = np.array([jac[:, 4], jac[:, 4]+motion])
        reference = calibration.copy()
        reference[:, 4] += .75
        reference[1, 0] -= .1
        out = budget(jac, shifts, p, calibration, reference, .2, .2)
        for key, expected in [('p2_linearization', [-.5, 0.]), ('nominal_mesh', [.75, 0.]),
                              ('mesh_position', [0., -.05])]:
            np.testing.assert_allclose(out['bias_nrad'][key], expected, atol=1.e-14)
        np.testing.assert_allclose(out['total_bias_nrad'], [.25, -.05])
        for key, expected in [('training', [.04, .01]), ('markers', [0., .01]), ('future', [.04, .04])]:
            np.testing.assert_allclose(out['covariance_nrad2'][key], np.diag(expected), atol=1.e-14)
        fine = budget(jac, shifts, p, calibration, reference, .01, .01)
        np.testing.assert_allclose(fine['total_bias_nrad'], out['total_bias_nrad'])
        self.assertLess(fine['expected_joint_coverage'], out['expected_joint_coverage'])
        with self.assertRaises(ValueError):
            budget(jac, shifts, p, calibration, reference, 0., .2)
