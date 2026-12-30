import unittest

import numpy as np

from benchmarks.fin_moment_fit import RATES, audit, fit, projection, ratio


class MomentFits(unittest.TestCase):
    def test_adjoint_integral(self):
        t = np.array([0., .2, .41, 1., 2., 400.])
        y = np.column_stack((np.sin(t), np.cos(t)))
        w, grouped = projection(t)
        np.testing.assert_allclose(grouped.sum(1), 1.)
        expected = w[:-1]@y
        report = audit(t, y, [0., 0.], 0., 1., 7., RATES)
        np.testing.assert_allclose(report["residual_K"],
                                   expected[:, 1]-ratio(RATES, 7.)*expected[:, 0], atol=1e-12)

    def test_reconstruct_common_corrections(self):
        t = np.linspace(0., 300., 101)
        y = np.column_stack((.2+.03*np.cos(t), -.1+.035*np.sin(t)))
        data = [(t, y), (t[:-3], y[:-3])]
        for flag in (False, True):
            out = fit(data, nonnegative=flag)
            self.assertLessEqual(out["radius_K"], .036)
            for run in out["runs"]:
                self.assertLessEqual(np.max(np.abs(run["corrections_K"])), out["radius_K"]+1e-8)
                self.assertLess(run["fitted"]["max_error_K"], 1e-8)
                self.assertLess(max(map(abs, run["fitted"]["first_error_K"])), 1e-8)
                if flag:
                    self.assertGreaterEqual(min(run["fitted"]["min_sample_K"]), -1e-8)
