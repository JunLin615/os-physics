import unittest

from benchmarks.layer_ledger import ledger, snapshot
from benchmarks.layer_sparse_ledger import snapshot as sparse


class IndependentAssembly(unittest.TestCase):
    def test_dense_sparse(self):
        a, b = snapshot(), sparse()
        self.assertEqual(a["free"], b["free"])
        self.assertEqual(a["weight"], b["weight"])
        for one, two in [(a, b), (b, a)]:
            row = ledger(one, two)
            self.assertLess(abs(row["change_N"]), 1e-8)
            self.assertLess(abs(row["terms"]["adjoint_residual_N"]), 1e-16)
