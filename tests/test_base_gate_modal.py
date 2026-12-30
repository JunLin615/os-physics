import unittest
from unittest.mock import patch

import numpy as np
from scipy.sparse import csr_matrix

from benchmarks.base_gate_axes import modal_means


class ModalWindows(unittest.TestCase):
    def test_constant_load(self):
        # q''+2 w q'+w² q=1, then one pole at w. The resulting
        # repeated-pole unit step is (1-exp(-x)*(1+x+x²/2))/w².
        w = 216.83874299135/2
        times = np.array([0., .05])
        pairs = np.array([[[.005, .018], [.015, .022]],
                          [[.015, .022], [.005, .018]]])

        def primitive(t):
            x = w*t
            return (x+np.exp(-x)*(3+2*x+x*x/2))/w**3

        def assemble(nx, *, transverse, bounds_m, allow_partial):
            return (csr_matrix([[1.]]), csr_matrix([[w*w]]), np.ones((1, 1)),
                    np.array([bounds_m]), 1.)

        with patch("benchmarks.base_gate_axes.assemble", assemble):
            values = modal_means(1, 1, 1, dict(first=2., second=3.), times,
                                 -np.ones((2, 1)), 1/w, pairs)
        expected = (np.diff(primitive(pairs))/np.diff(pairs))[:, :, 0] @ [2., -3.]
        np.testing.assert_allclose(values, expected, atol=1e-15, rtol=0.)
