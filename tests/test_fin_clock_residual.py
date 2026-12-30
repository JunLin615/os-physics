from functools import partial
import json
from pathlib import Path
import unittest

import numpy as np

from benchmarks.fin_clock_domain import Filter
from benchmarks.fin_clock_residual import compare, integrate
from benchmarks.fin_galerkin import ports


class FinResidual(unittest.TestCase):
    def test_whole_span_balance(self):
        # Uniform contact covers the entire rod. Integrate the PDE once.
        probe = dict(span_m=[0., .1], capacity_J_K=.1, contact_W_K=.4, lead_W_K=.2)
        rod = dict(length_m=.1, axial_W_m_K=.003, side_W_m_K=2.,
                   capacity_J_m_K=3., probes=[probe])
        for frequency in [0., .5]:
            s = 2j*np.pi*frequency
            expected = np.linalg.solve([[.6+.3*s, -.4], [-.4, .6+.1*s]], [1., 0.])[1]
            z, radius = ports(rod, frequency, 5, max_length=.01)
            self.assertLess(abs(z[0]-expected), radius[0])
            self.assertAlmostEqual(abs(z[0]-expected), 0., places=11)
        with self.assertRaises(ValueError):
            ports(rod, 0., 0)
        probe["lead_W_K"] = 0.
        # With no lead at DC the bead follows the rod mean.
        z, _ = ports(rod, 0., 4)
        self.assertAlmostEqual(z[0], 5., places=11)
        probe["lead_side_W_K"] = .01
        with self.assertRaises(ValueError):
            ports(rod, 0., 4)

    def test_filter_residual_and_port_allowance(self):
        model = json.loads((Path(__file__).parents[1]/"examples/fin_channels.json").read_text())
        run = model["runs"][1]
        centre, half = np.array([.12, 20., 0.]), np.array([.02, 20., .5])
        coarse = Filter(run, 1, 0, 1., integrator=partial(integrate, degree=4))
        fine = Filter(run, 1, 0, 1., integrator=integrate)
        actual = fine.evaluate(centre, half)[0]
        gap = abs(actual-coarse.evaluate(centre, half)[0])
        self.assertGreater(max(gap), 1e-9)
        self.assertLess(max(gap), coarse.radius+fine.radius)
        approx = Filter(run, 1, 0, 1.+.002j, integrator=integrate, port_error=.002)
        z, jac, change, remainder = approx.evaluate(centre, half)
        for sign in (1, -1):
            trial = fine.evaluate(centre+sign*half, np.zeros(3))[0]
            self.assertTrue(np.all(abs(trial-z) <= change))
            self.assertTrue(np.all(abs(trial-z-sign*jac@half) <= remainder))

    def test_fixed_targets(self):
        result = compare()
        for row in result["controls"]:
            for p in row["space"]:
                self.assertTrue(np.all(np.array(p["difference_K_W"]) <= p["radius_K_W"]))
            self.assertLess(max(row["space"][-1]["radius_K_W"]), 1e-7)
            for channel in row["channels"]:
                self.assertLess(channel["max_ode_difference_uK"], 1e-6)
        shared, split = result["checks"]
        self.assertLess(shared["best"]["residual_uK"], 1e-4)
        self.assertGreater(split["smallest_excluded_lp_uK"], 1.)
        self.assertEqual(split["pending"], 0)
        self.assertTrue(1. < split["best"]["residual_uK"] < 1.06)
