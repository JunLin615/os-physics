import unittest

import numpy as np

from benchmarks.shoe_ramp_holdout import compare, contrast


class Holdout(unittest.TestCase):
    def test_interior(self):
        def run(values):
            return dict(status="within_source_tolerance",
                        iterations=[dict(samples_K=values, deposited_J=1.)])
        a = run([[300.], [300.]])
        b = run([[299.], [300.]])
        out = contrast(a, b, 2)
        self.assertEqual(out["signed_at_max_K"], -1.)
        self.assertEqual(out["sample"], 1)
        self.assertEqual(out["max_abs_endpoint_K"], 0.)
        self.assertIn("unresolved", contrast(a, dict(status="unresolved"), 2))

    def test_common_start(self):
        result = compare(samples=4, baths=[295.])
        for method in ("DOP853", "Radau"):
            for run in result[method]["runs"]:
                self.assertEqual(run["status"], "within_source_tolerance")
                row = run["iterations"][-1]
                self.assertEqual(row["states_K"][0], result["preparation"]["end_K"])
                self.assertEqual(len(row["samples_K"]), 4)
                np.testing.assert_allclose(row["states_K"][-1], row["samples_K"][-1],
                                           rtol=0, atol=1e-12)
