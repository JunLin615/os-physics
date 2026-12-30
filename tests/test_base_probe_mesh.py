import unittest

import numpy as np

from benchmarks.base_probe_mesh import study


class ProbeMesh(unittest.TestCase):
    def test_coupled_sampling_and_mode_clusters(self):
        rows = {r["axis"]: r for r in study()}
        self.assertIn("repeated", rows["mirror"]["truncation_error"])
        self.assertEqual(len(rows["y"]["candidates"]), 2)
        for row in rows.values():
            self.assertEqual(row["point_m"], [.2, .08, .06])
            first = row["candidates"][0]
            for p in row["candidates"]:
                np.testing.assert_allclose(p["projected_m"], row["point_m"], atol=1e-14, rtol=0.)
                np.testing.assert_allclose(p["predicted_m"], first["predicted_m"], atol=1e-14, rtol=0.)
                if "truncation_error" not in row:
                    reduced = p["reduced"]
                    self.assertTrue(np.all(np.abs(reduced["reduced_minus_full_m"]) <= reduced["bound_m"]))
        coarse, fine = [rows[k]["candidates"][0] for k in ("base", "all")]
        change = abs(fine["predicted_m"][1]-coarse["predicted_m"][1])
        self.assertGreater(change, sum(p["reduced"]["bound_m"][1] for p in (coarse, fine)))
