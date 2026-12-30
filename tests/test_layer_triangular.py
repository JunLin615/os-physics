import unittest

from benchmarks.layer_triangular import audit, substitute


class TriangularLedger(unittest.TestCase):
    def test_distinct_permutations(self):
        # L U [1,2,3] = L [4,9,12] = [4,17,43].
        stage = dict(rows=[1, 2, 0], columns=[2, 0, 1], scaled_rhs=[17, 43, 4],
                     lower=[[1, 0, 0], [2, 1, 0], [1, 3, 1]],
                     upper=[[2, 1, 0], [0, 3, 1], [0, 0, 4]])
        self.assertEqual(substitute(stage), [3, 1, 2])
        with self.assertRaises(ValueError):
            substitute(dict(stage, rows=[1, 1, 0]))
        with self.assertRaises(ValueError):
            substitute(dict(stage, lower=stage["upper"]))

    def test_isolate_each_change(self):
        system = dict(free=[False, True], weight=[2, 0],
                      K_N_m=[[5, -3], [-3, 4]], force_N=[1, 4])
        a = dict(snapshot=system, rows=[0], columns=[0], lower=[[1]], upper=[[1]],
                 scale=[.5], scaled_rhs=[2], scaled_K=[[1]], inner=[2],
                 u_m=[0, 1], reading_N=-8)
        b = dict(a, upper=[[2]], inner=[.75], u_m=[0, .25], reading_N=-3)
        self.assertEqual(audit(a, b), dict(factor_N=3, substitution_N=.75,
                                          rescale_N=.75, evaluation_N=.5,
                                          displayed_N=5, closure_N=0))
        for key in ("snapshot", "scale", "scaled_K", "scaled_rhs", "rows", "columns"):
            with self.assertRaisesRegex(ValueError, key):
                audit(a, dict(b, **{key: None}))
