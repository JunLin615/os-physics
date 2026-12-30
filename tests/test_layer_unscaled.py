import unittest

from benchmarks.layer_unscaled import dense, reference


class Unscaled(unittest.TestCase):
    def test_pivot(self):
        self.assertEqual(dense([[0, 2], [1, 1]], [4, 5]), [3, 2])
        with self.assertRaises(ArithmeticError):
            dense([[1, 1], [2, 2]], [1, 2])

    def test_cancelled_scaling(self):
        system = dict(free=[False, True], weight=[2, 0],
                      K_N_m=[[5, -3], [-3, 4]], force_N=[1, 4])
        stage = dict(snapshot=system, rows=[0], columns=[0], lower=[[1]], upper=[[1]],
                     scale=[.5], scaled_rhs=[2], scaled_K=[[2]], inner=[2],
                     u_m=[0, 1], reading_N=-8)
        r = reference(stage)
        self.assertEqual(float(r["unscaled_N"]), -8)
        self.assertEqual(r["max_free_residual_N"], 0)
        self.assertEqual(r["scaling_N"], 3)
        self.assertEqual(r["factor_N"], -3)
        self.assertEqual(r["displayed_minus_unscaled_N"], 0)
