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
