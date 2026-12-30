import unittest
import numpy as np

from benchmarks.layer_balance import study, thermal_weights


class Balance(unittest.TestCase):
    def test_moments(self):
        for r in range(1, 4):
            x = np.array([0.]*(4-r)+[.02]*r)
            # For affine T the expected moments are the P1 mass matrix times T.
            expected = (x+x.sum())/20
            np.testing.assert_allclose(thermal_weights(x, [0., .01, .02]), expected,
                                       rtol=1e-14, atol=0.)

    def test_two_sided(self):
        for heated in (False, True):
            result = study(3, heated)
            for key in ("independent", "replay"):
                row = result[key]
                np.testing.assert_allclose(row["side_N"], [[350, 0, 0], [-350, 0, 0]],
                                           atol=1e-9, rtol=0)
                self.assertLess(row["imbalance_N"], 1e-9)
                self.assertLess(row["free_N"], 1e-9)
            self.assertEqual(len(result["stress_Pa"]), 48)
            self.assertLess(max(result["stress_error_Pa"]), 1e-5)
            self.assertLess(result["displacement_error_m"], 1e-17)
            self.assertEqual(len(result["jumps"]), 2)
            jump = np.max(np.abs([face["left_minus_right_Pa"] for face in result["jumps"]]))
            if heated:
                self.assertGreater(jump, 1e5)
            else:
                self.assertLess(jump, 1e-5)
