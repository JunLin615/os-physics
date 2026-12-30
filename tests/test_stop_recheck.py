import unittest
from unittest.mock import patch

import numpy as np
from scipy.sparse import csr_matrix, eye

from os_physics import _stops


class RoundedContact(unittest.TestCase):
    def test_step_rounds_to_gap(self):
        # Unit gap and stiffness, six equal samples on the same DOF.
        # The exact Newton step is -1/4. One spacing toward zero leaves
        # positive d+advance, yet adding the step to 1.25 rounds to 1.
        sample = (csr_matrix(np.ones((6, 1))), np.ones(6)/6, np.zeros((6, 3)),
                  [(slice(0, 6), np.array([1., 0., 0.]), 1., 1., True)])
        history = []
        u = np.array([1.25])

        def factor(matrix, hint):
            def solve(rhs):
                return np.array([np.nextafter(-.25, 0.) if rhs[0] else 0.])
            return solve

        with patch.object(_stops, "_samples", return_value=sample), patch.object(_stops, "factor", factor):
            _, _, iterations, _ = _stops.equilibrium(
                [{}], None, None, None, eye(1), np.ones(1), u, eye(1), "", history=history)
        self.assertEqual(iterations, 2)
        self.assertEqual(history[0]["predicted"], list(range(6)))
        self.assertEqual(history[0]["actual"], [])
        self.assertFalse(history[0]["accepted"])
        self.assertTrue(history[1]["accepted"])
