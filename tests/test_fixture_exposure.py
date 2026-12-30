import unittest

import numpy as np
from scipy.linalg import expm
from scipy.sparse import csr_matrix

from benchmarks.fixture_events import exponential_samples
from benchmarks.fixture_feedback import study
from benchmarks.fixture_live import transient


class Exposure(unittest.TestCase):
    def test_fixed_top_and_dense_reference(self):
        # Free-block mass diagonal .4, off-diagonal .2 on one tetrahedron.
        K = np.diag([1., 2., 3., 4.]) + .1
        x = np.array([3., 4., 0., 1.])
        q = np.array([2., 1., 0., 0.])
        steady = np.linalg.solve(K[:2, :2], q[:2] - K[:2, 2:] @ x[2:])
        for cells, mass in ((None, np.eye(2)), (np.arange(4)[None], .2*(np.eye(2)+1))):
            rows = exponential_samples(csr_matrix(K), q, np.ones(4), [2, 3], x, .5, 4, cells=cells)
            for i, row in enumerate(rows, 1):
                step = expm(-i*.125*np.linalg.solve(mass, K[:2, :2]))
                np.testing.assert_allclose(row[:2], steady+step @ (x[:2]-steady), atol=1.e-12, rtol=0.)
                np.testing.assert_array_equal(row[2:], x[2:])

    def test_frozen_only_and_quadrature(self):
        with self.assertRaises(ValueError):
            transient({}, 2, exponential=True)
        source = study("P1", trilinear=True, include_temperature=True, heater_W=1.e-5)
        result = transient(source, 2, frozen=True, exponential=True)
        a, b, c = [r["tilt_nrad"] for r in result["history"]]
        self.assertAlmostEqual(result["coarse_mean_nrad"], (a+c)/2)
        self.assertAlmostEqual(result["simpson_nrad"], (a+4*b+c)/6)
