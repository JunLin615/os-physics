import unittest

from benchmarks.shoe_rational import audit, linear, trace


class UnscaledSolve(unittest.TestCase):
    def test_exact_binary_and_pivot(self):
        row = dict(matrix=[[0., 3.], [2., 1.]], rhs=[1., 1.], step=[.5, .5])
        out = linear(row)
        self.assertEqual(out["rounded_m"], [1/3, 1/3])
        self.assertEqual(out["native_error_m"], 1/6)
        self.assertEqual(out["rounded_residual_N"], 2**-54)
        row["matrix"][1][0] = 0.
        with self.assertRaisesRegex(ValueError, "singular"):
            linear(row)

    def test_two_updates(self):
        frozen = trace()
        rows = audit(frozen)
        self.assertEqual(rows[0]["mismatch_Pa"], frozen["mismatch_Pa"])
        self.assertEqual([r["replaced"] for r in rows],
                         [[a, b] for a in (False, True) for b in (False, True)])
        self.assertTrue(all(r["accepts_default"] for r in rows))
        frozen["solves"][0]["rhs"][0] += 1
        with self.assertRaisesRegex(ValueError, "different initial"):
            audit(frozen)
