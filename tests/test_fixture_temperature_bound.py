import unittest

import numpy as np
from scipy.sparse import csr_matrix

from benchmarks.fixture_impulse_heat import frozen_temperature


class TemperatureBound(unittest.TestCase):
    def test_consistent_limit(self):
        # One equal-capacity tetrahedron with an antisymmetric forcing.
        # The rank-one part vanishes on the forcing direction.
        q = np.array([1., -1., 0., 0.])
        C = (np.eye(4)+1)/5
        obs = csr_matrix([q/2])
        local = dict(node_ids=[0,1], nodal_J=[[-1,-1], [1,1]])
        row = frozen_temperature(local, np.zeros(4), np.ones(4), np.arange(4),
                                 obs, "consistent")
        self.assertAlmostEqual(row["max_station_K"], (obs @ np.linalg.solve(C, q))[0])
        self.assertAlmostEqual(row["max_station_K"], 5.)

    def test_nonzero_residual_and_dirichlet(self):
        obs = csr_matrix([[0., .5, .5], [1., 0., 0.]])
        local = dict(node_ids=[0,1], nodal_J=[[1., 2.], [-2., 3.]])
        args = [local, [20., 1., 2.], [1., 2., 3.], np.array([1,2]), obs, "lumped"]
        result = frozen_temperature(*args)
        self.assertEqual(result["station_K"][1], 0.)
        for value in (-2., 3.):
            A = np.diag([2., 3.])+np.array([[1., -1.], [-1., 1.]])
            actual = np.linalg.solve(A, [1.-value, 2.])
            self.assertLessEqual(abs(actual.mean()), result["max_station_K"])
            self.assertLessEqual(max(abs(actual)), result["max_free_K"])
        local["nodal_J"][1].reverse()
        self.assertIn("unresolved", frozen_temperature(*args))
