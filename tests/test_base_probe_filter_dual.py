import unittest

import numpy as np

from benchmarks.base_probe_dual import study


class FilterDual(unittest.TestCase):
    def test_signed_sum_for_short_and_long_memory(self):
        for tau in (.0001, .005, .1):
            row = study(1, 2, steps=2, tau=tau)
            parts = row["affine_contributions_m"]
            np.testing.assert_allclose(parts["retained"], 0., atol=1e-16)
            np.testing.assert_allclose(row["affine_closure_m"], 0., atol=1e-16)
            delta = np.subtract(row["enriched_lag_shift_m"], row["trial_lag_shift_m"])
            np.testing.assert_allclose(np.sum(list(row["lag_interaction_m"].values()), axis=0),
                                       delta, atol=1e-16)

    def test_interaction_decays(self):
        shifts = [study(1, 2, steps=n)["lag_interaction_m"] for n in (2, 8)]
        for group in ("axial", "section", "mixed"):
            a, b = (np.linalg.norm(s[group]) for s in shifts)
            self.assertLess(b, a/10)
