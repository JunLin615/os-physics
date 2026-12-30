import unittest

import numpy as np
from scipy.sparse import csr_matrix

from benchmarks.fixture_cooling import study
from benchmarks.fixture_feedback import _cool, frozen_forms, study as feedback
from benchmarks.fixture_transfer import BATH


class AdjointReturn(unittest.TestCase):
    def setUp(self):
        self.K = csr_matrix([[1., 0., -1.], [0., 1., -1.], [-1., -1., 2.]])
        self.H = csr_matrix([[1., 0., 0.]])
        self.G = csr_matrix([[0., 1., 0.]])
        self.xyz = np.eye(3)

    def test_indefinite_return(self):
        # An off-diagonal boundary entry c gives eigenvalues ±c/2.
        forms = frozen_forms(self.K, [2], self.H, self.G, np.array([3.]), 0,
                             self.xyz, self.xyz[1:2], np.array([1.]))
        self.assertAlmostEqual(forms["mixed"]["min_extra_W_per_K"], -1.5)
        self.assertAlmostEqual(forms["mixed"]["min_total_W_per_K"], -.5)
        self.assertAlmostEqual(forms["adjoint"]["min_extra_W_per_K"], 0.)
        self.assertAlmostEqual(forms["adjoint"]["min_total_W_per_K"], 1.)
        self.assertEqual(forms["mixed"]["moment_error_Wm"], [1., -1., 0.])
        self.assertEqual(forms["adjoint"]["moment_error_Wm"], [0.]*3)
        t = _cool(self.K, [2], self.G, np.array([3.]), readout=self.G)
        np.testing.assert_allclose(t, [.1, .1-.75*(300.1-BATH), .1])

    def test_no_pressure(self):
        empty = self.G[:0]
        forms = frozen_forms(self.K, [2], empty, empty, np.empty(0), 0,
                             self.xyz, self.xyz[:0], np.empty(0))
        self.assertEqual(forms["support"], 0)
        self.assertEqual(forms["mixed"], forms["adjoint"])
        self.assertEqual(forms["mixed"]["min_total_W_per_K"], 1.)

    def test_feedback_and_conservation(self):
        args = dict(thermal_plane=2, thermal_layers=1, mechanical_plane=1,
                    mechanical_layers=1, mechanical_cooling=True, adjoint=True)
        row = study(**args)
        self.assertLess(row["gradient_minus_uniform"]["max_abs_delta_K"], 2e-9)
        for label in ("uniform", "gradient"):
            run = row[label]
            forms = run["frozen"]
            self.assertEqual(run["heat_return"], "adjoint")
            self.assertLess(abs(run["history"][-1]["balance_W"]), 1e-9)
            self.assertLess(forms["mixed"]["min_extra_W_per_K"], -1e-6)
            self.assertGreater(forms["adjoint"]["min_extra_W_per_K"], -1e-14)
            for name in ("mixed", "adjoint"):
                f = forms[name]
                self.assertGreater(f["min_total_W_per_K"], 0.)
                self.assertLess(f["residual_W_per_K"], 1e-12)
                self.assertLess(abs(f["power_error_W"]), 1e-14)
                np.testing.assert_allclose(f["moment_error_Wm"], 0., atol=1e-15)
        failed = study(**args, max_steps=1)
        self.assertIn("unresolved", failed)
        self.assertIn("frozen", failed["uniform"])

    def test_invalid(self):
        with self.assertRaises(ValueError):
            feedback(adjoint=True)
        with self.assertRaises(ValueError):
            frozen_forms(self.K, [2], self.H, self.G, np.array([-1.]), 0,
                         self.xyz, self.xyz[1:2], np.array([1.]))
