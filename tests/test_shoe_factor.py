import unittest

from benchmarks.shoe_factor import capture, compare, evaluate, trace


class ShoeFactor(unittest.TestCase):
    def test_roundtrip(self):
        frozen = trace()
        record = capture(frozen)
        out = compare(frozen, record)
        self.assertTrue(all(out["equal"].values()))
        self.assertEqual(out["local_mismatch_Pa"], record["mismatch_Pa"])
        for key in ("factor_shift_m", "solve_shift_m", "combined_m"):
            self.assertLess(out["local"][key], 1e-18)
        record["rhs"][0] += 1.
        self.assertIn("unresolved", compare(frozen, record))

    def test_permutations(self):
        # A=[[0,0,4],[2,0,0],[0,3,0]], permuted to diag(3,4,2).
        record = dict(rows=[1,2,0], columns=[2,0,1], data=[2.,3.,4.],
                      indices=[1,2,0], indptr=[0,1,2,3], scale=[1.,1.,1.],
                      lower=[[1.,0.,0.],[0.,1.,0.],[0.,0.,1.]],
                      upper=[[3.,0.,0.],[0.,4.,0.],[0.,0.,2.]],
                      rhs=[12.,2.,6.], scaled_step=[1.,2.,3.])
        result = evaluate(record)
        self.assertEqual(result["factor_shift_m"], 0.)
        self.assertEqual(result["combined_m"], 0.)
