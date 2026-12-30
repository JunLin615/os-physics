import itertools
import unittest

import numpy as np
from scipy.sparse import csr_matrix

from benchmarks.shoe_strip_graded import _timing, compare


class Timing(unittest.TestCase):
    def test_all_vertices(self):
        loads = np.array([[3., 2.], [5., 4.], [6., 1.]])
        w = np.array([.3, .7])

        def matrices(i):
            return (csr_matrix([[2.+i*.05, -.2], [-.2, 3.]]),
                    csr_matrix([[1., .5], [.05*i, .9]]))

        def run(choices):
            u = np.zeros(2)
            total = 0.
            for i in range(6):
                j, k = divmod(i, 2)
                a, b = matrices(i)
                u = np.linalg.solve(a.toarray(), b @ u+loads[j]*(choices[j] == k))
                total += [0., 0., 0., .25, .5, .25][i]*(w @ u)
            return total

        r = _timing(loads, 2, [0, 1], w, 2, matrices)
        for key, n in (("common_K", 1), ("independent_K", 2)):
            values = [run(np.reshape(c, (3, n))) for c in itertools.product(range(2), repeat=3*n)]
            np.testing.assert_allclose(r[key], [min(values), max(values)], atol=1e-14, rtol=0.)
            self.assertAlmostEqual(r["uniform_K"], np.mean(values))

    def test_strip(self):
        r = compare(True, bins=2, depths=(2,), heat_substeps=2, timing=True)["cases"][0]
        self.assertLess(abs(r["timing"]["uniform_defect_K"]), 1e-17)
        lo, hi = r["timing"]["independent_K"]
        self.assertLess(lo, r["exposure_K"])
        self.assertLess(r["exposure_K"], hi)
