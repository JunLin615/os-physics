import unittest

import numpy as np

from benchmarks.fin_transfer import compare, predict
from benchmarks.fin_refit import response
from benchmarks.fin_holdout import X


class Transfer(unittest.TestCase):
    def test_no_second_temperature_needed(self):
        t = np.array([0., .2, 1., 3., 15., 60., 600.])
        y = response(t, [.1, 40., 10.], 300, 7.5, X)
        fits, pred = predict(t, y[:, :3], t)
        np.testing.assert_allclose(pred["primary"], y, atol=1e-8)
        report, _ = compare(pred, y)
        self.assertTrue(report["passes"])
        self.assertEqual(fits["fast"]["cells"], 300)

    def test_pooled_win_does_not_override_a_tie(self):
        y = np.ones((2, 6))
        fields = dict(primary=y, step=y*2, fast=y*3)
        fields["step"][:, 0] = 1
        report, errors = compare(fields, y)
        self.assertFalse(report["passes"])
        self.assertEqual(report["wins"], dict(step=False, fast=True))
        self.assertEqual(errors["fast"][-1, 5], 2.)
        with self.assertRaises(ValueError):
            compare(fields, y[:, :3])
