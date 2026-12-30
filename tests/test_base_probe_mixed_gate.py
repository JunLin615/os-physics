import unittest

import numpy as np

from benchmarks.base_probe_mixed import study


class MixedTail(unittest.TestCase):
    def test_registered_mixed_spectrum(self):
        result = study()
        self.assertEqual((result["omitted_under"], result["omitted_over"]), (29, 35))
        self.assertTrue(np.all(result["time_check"]))
        for key in ("affine", "lag", "decay"):
            self.assertEqual(result[key]["covered"], [True]*5)
            self.assertFalse(any(result[key]["sign_resolved"]))
        self.assertLess(result["decay"]["remainder_m"][2], 3e-9)
        self.assertGreater(abs(result["decay"]["residual_m"][1]),
                           abs(result["lag"]["residual_m"][1]))
