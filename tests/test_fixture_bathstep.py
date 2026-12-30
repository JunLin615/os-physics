import unittest

import numpy as np
from scipy.sparse import csr_matrix, diags

from benchmarks.fixture_bathstep import advance, exponential, switch
from benchmarks.fixture_feedback import study
from benchmarks.fixture_transfer import BATH


class BathSwitch(unittest.TestCase):
    def test_single_pole_and_cycle(self):
        K = csr_matrix([[1., -1.], [-1., 1.]])
        args = K, np.array([1., 0.]), np.ones(2), [1], np.array([.25, 1.]), 1., 3
        run = advance(*args, lambda t: (np.array([True]), diags([4., 0.])))
        # x_{n+1} = (2 + x_n)/6.
        self.assertAlmostEqual(run["final"][0], .4+(.25-.4)/6**3)
        self.assertEqual(run["final"][1], 1.)
        self.assertAlmostEqual(run["history"][-1]["extra_W"], 4*run["final"][0])

        exact = exponential(K+diags([4., 0.]), *args[1:5], .1)
        self.assertAlmostEqual(exact[0], .4-.15*np.exp(-.5))

        def cycle(t):
            state = t[0] > .75
            return np.array([state]), diags([4.*state, 0.])

        self.assertEqual(advance(*args, cycle)["unresolved"], "support cycle")
        self.assertEqual(advance(*args, cycle, 1)["unresolved"], "iteration limit")

    def test_no_switch_retains_direct_equilibrium(self):
        source = study("P1", trilinear=True, include_temperature=True,
                       heater_W=1.e-5, cut_plane=2)
        result = switch(source, 2, BATH, .02, 3)
        self.assertLess(abs(result["direct_final_W"]-source["history"][-1]["extra_W"]), 1.e-9)
        self.assertLess(result["history"][-1]["residual_W"], 1.e-12)
