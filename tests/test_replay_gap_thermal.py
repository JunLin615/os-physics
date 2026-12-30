from fractions import Fraction as Q
import unittest

import numpy as np

from benchmarks.replay_gap_thermal import audit, _solve
from benchmarks.replay_gap_uniform import experiment


class ThermalAttribution(unittest.TestCase):
    def test_coupled_conductors(self):
        matrix = [[Q(2), Q(-1)], [Q(-1), Q(2)]]
        self.assertEqual(_solve(matrix, [[1, 0], [1, -1]]),
                         [(Q(2, 3), Q(1, 3)), (Q(1, 3), Q(-1, 3))])

    def test_matches_mechanical_input(self):
        report = audit()
        stages = report["contributions"]
        t = np.array(experiment(10000)["temperature_error_K"])
        np.testing.assert_array_equal(stages["total"]["free_error_K"], t[report["free_nodes"]])
        self.assertEqual(len(report["free_nodes"]), 18)
        for key in ("free_error_K", "mean_normal_m"):
            terms = np.array([stages[k][key] for k in ("element", "assembly", "boundary", "solve")])
            np.testing.assert_allclose(terms.sum(axis=0), stages["total"][key], rtol=0,
                                       atol=np.max(abs(terms))*1.e-15)
