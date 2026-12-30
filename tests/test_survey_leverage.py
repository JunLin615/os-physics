import unittest

import numpy as np

from benchmarks.window_survey import request
from os_physics.window_survey import solve


class Leverage(unittest.TestCase):
    def test_single_contrast(self):
        # For square corners the saddle is the sole plane-free contrast.
        for s in (1e-15, 1e-17):
            data = request()
            data["csv_text"] = data["csv_text"].replace(",1e-9", f",{s}", 1)
            variance = np.square([s, 1e-9, 1e-9, 1e-9])
            contrast = np.array([-1, -1, 1, 1])
            for common in ({}, data["shared_m"], {"bias": dict.fromkeys(
                    data["shared_m"]["reference"], .1)}):
                r = solve(**dict(data, shared_m=common))
                amplitude = contrast @ r["raw_m"]
                np.testing.assert_allclose(r["residual_sigma_m"], variance/np.sqrt(sum(variance)),
                                           rtol=1e-12, atol=0)
                np.testing.assert_allclose(r["residual_m"], contrast*variance*amplitude/sum(variance),
                                           rtol=1e-12, atol=0)
                self.assertAlmostEqual(r["chi_square"], amplitude**2/sum(variance))

    def test_rank_limit(self):
        data = request()
        data["csv_text"] = data["csv_text"].replace(",1e-9", ",1e-19", 1)
        with self.assertRaisesRegex(ValueError, "unresolved datum"):
            solve(**data)
