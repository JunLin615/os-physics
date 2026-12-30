from fractions import Fraction as F
import unittest
from unittest.mock import patch

import numpy as np

from benchmarks.panel_heater_spill import spill_cost, spill_energy
from benchmarks.panel_joint_readout import joint
from test_panel_joint_readout import case


class Spill(unittest.TestCase):
    def test_contact_quadrature_and_root_direction(self):
        for c in (.51, 1., -1.):
            # Two Gauss sites on each half patch. Retain the plate
            # and wire series terms, dropping lateral conduction.
            g = np.repeat([1+c, 1-c], 2)*.05
            y = np.tile(.75+.2*np.polynomial.legendre.leggauss(2)[0], 2)
            load = np.r_[.1*(y-.5), -.1]
            self.assertAlmostEqual(load.sum(), 0.)
            matrix = np.diag(np.r_[.0025+g, .01+sum(g)])
            matrix[-1, :-1] = matrix[:-1, -1] = -g
            self.assertAlmostEqual(load@np.linalg.solve(matrix, load), float(spill_energy(c)))
            cost = spill_cost(c, .05, 1., 1e-6)
            exact = spill_energy(c)*F(.05)*F(1e-6)**2/F(41, 10000)
            self.assertGreaterEqual(cost**2, exact)
            self.assertLess((cost-F(1, 10**18))**2, exact)
            self.assertEqual(spill_cost(c, 0., 1., 1.), 0)

    @patch("benchmarks.panel_joint_readout.rebuild", return_value={"a": [0., 0., 0.]})
    def test_spill_only_until_sample(self, _):
        cal, records = case()
        args = dict(neighborhood_radii=[0]*5, causal=True)
        r = joint(cal, records, .0001, spill_fraction=1e-5, **args)["neighborhood"]
        self.assertLess(r["remaining_K"][1], r["causal"]["remaining_K"][0])
        self.assertLess(r["causal"]["remaining_K"][1], .0001)
        with self.assertRaises(ValueError):
            joint(cal, records, .0001, spill_fraction=1.01, **args)
