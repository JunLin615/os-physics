import unittest

import numpy as np

import test_partner_temperature as fixtures
from benchmarks.shoe_partner_release import balance, envelope
from benchmarks.shoe_partner_steps import advance
from benchmarks.shoe_partner_timing import compare


class ReleaseBounds(unittest.TestCase):
    def test_arbitrary_impulses(self):
        C = np.array([2., .3, 1.])
        K = np.outer([1., -1., 0.], [1., -1., 0.])
        contact = np.array([np.outer(jump, jump) for jump in
                            ([0., 1., -1.], [1., 0., -1.])])
        heat = np.array([[1., 3., 4.], [1., 2., 3.]])
        weights = np.array([[1., 1.], [-2., 3.]])
        limits = envelope(C, K, contact, heat, .1, weights)
        for q, (lo, hi) in enumerate(limits.transpose(0, 2, 1)):
            for time in (0., .03, .07, .1):
                T = np.zeros(3)
                flow = np.zeros(2)
                for G, Q in zip(contact, heat):
                    for i, dt in enumerate((time, .1-time)):
                        T, mean = advance(C, K, G, np.zeros(3), dt, T)
                        flow += dt*(G @ mean)[:2]
                        if i == 0:
                            T += Q*np.array([q, q, 1-q])/C
                self.assertTrue(np.all(lo <= weights @ flow))
                self.assertTrue(np.all(hi >= weights @ flow))
        with self.assertRaises(ValueError):
            envelope(C, K, contact, -heat, .1, weights)
        unresolved = balance(C, K, contact, heat*0, .1, np.ones(2))
        self.assertIsNone(unresolved["share_bounds"])
        self.assertIsNone(unresolved["node_bounds_J"])

    def test_split_at_net_balance(self):
        fixtures.PressureHeating.setUpClass()
        output = compare(fixtures.PressureHeating.rows, 4)
        cases = output["cases"]
        lo, hi = output["release"]["share_bounds"]
        low, high = np.array(output["release"]["node_bounds_J"]).T
        for label in ("heat", "totals"):
            case = cases[label]
            self.assertLessEqual(lo, case["share"])
            self.assertLessEqual(case["share"], hi)
            self.assertTrue(np.all(low <= case["per_node_J"]))
            self.assertTrue(np.all(high >= case["per_node_J"]))
        np.testing.assert_allclose(np.add(output["totals_change_J"], output["release_change_J"]),
                                   np.subtract(cases["heat"]["per_node_J"],
                                               cases["coarse"]["per_node_J"]), atol=1e-18)
