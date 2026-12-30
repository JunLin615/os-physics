import unittest

from scipy import sparse
from scipy.linalg import eigh
from scipy.sparse.linalg import splu

from benchmarks.base_probe_sparse_patch import assemble, audit, inertia, study


class CutAudit(unittest.TestCase):
    def test_spectrum(self):
        M, K, *_ = assemble(1)
        square, modes = eigh(K.toarray(), M.toarray())
        for index in (2, 9, 32, 100):
            shift = (square[index-1]+square[index])/2
            self.assertEqual(inertia(K, M, shift)["below"], index)
        with self.assertRaisesRegex(ArithmeticError, "count mismatch"):
            audit(K, M, square[1:10], modes[:, 1:10], splu(M).solve)

    def test_singular_shift(self):
        with self.assertRaises((RuntimeError, ArithmeticError)):
            inertia(sparse.eye(3), sparse.eye(3), 1.)

    def test_shift_invert(self):
        report = study(2, 9, check_cut=True)["cut_check"]
        self.assertEqual(report["below"], 9)
        self.assertLess(report["mass_gram_max"], 1e-12)
        self.assertLess(report["max_relative_residual"], 1e-9)
