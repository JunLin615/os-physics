import unittest

import numpy as np

from benchmarks.base_probe_dual import study
from benchmarks.base_probe_ritz import study as modal


class ProbeDual(unittest.TestCase):
    def test_identity_and_modal_reference(self):
        exact = np.array(modal(2, counts=[1])["predicted_m"])
        errors = []
        for steps in (2, 8):
            row = study(1, 2, steps)
            np.testing.assert_allclose(row["closure_m"], 0., atol=1e-16)
            np.testing.assert_allclose(row["contributions_m"]["retained"], 0., atol=1e-16)
            errors.append(abs(row["enriched_m"]-exact))
        self.assertTrue(np.all(errors[1] < errors[0]/10))

    def test_different_filter(self):
        row = study(1, 2, steps=2, tau=.0001)
        np.testing.assert_allclose(row["closure_m"], 0., atol=1e-16)
        self.assertGreater(abs(row["correction_m"][0]), 1e-10)
        with self.assertRaises(ValueError):
            study(2, 2)
        with self.assertRaises(ValueError):
            study(tau=0.)
