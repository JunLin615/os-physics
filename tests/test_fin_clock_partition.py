from copy import deepcopy
from fractions import Fraction as Q
from itertools import product
import unittest

import numpy as np

from benchmarks.fin_clock_cover import audit_cover
from benchmarks.fin_clock_domain import relax
from benchmarks.fin_clock_enclosure import _search, exclude
from benchmarks.fin_clock_hull import audited_hull
from benchmarks.fin_clock_partition import CORNER, bands, minimum, restrict, summarize, variance


class CornerPartition(unittest.TestCase):
    def test_independent_bernoulli_variance(self):
        for ps in product([Q(0), Q(1, 4), Q(7, 8), Q(63, 64), Q(1)], repeat=3):
            w = ps[0]*ps[1]*ps[2]
            for part in bands():
                a, b = part["weight"]
                if a <= w <= b:
                    for p in ps:
                        self.assertLessEqual(4*p*(1-p), Q(part["variance"]))
        self.assertEqual(variance(1), 0)
        with self.assertRaises(ValueError):
            exclude(partition=1)

    def test_primal_and_dual_against_vertex_enumeration(self):
        band = [Q(7, 8), Q(63, 64)]
        for k in range(8):
            x = restrict([Q(i == k) for i in range(8)], band)
            self.assertEqual(sum(x), 1)
            self.assertGreaterEqual(min(x), 0)
            self.assertTrue(band[0] <= x[CORNER] <= band[1])
        for sign in (-1, 1):
            normal = [Q(sign*(i-2)**2, 7) for i in range(8)]
            expected = min(a*normal[2]+(1-a)*normal[i]
                           for a in band for i in range(8) if i != 2)
            self.assertEqual(minimum(normal, band), expected)

    def test_dual_with_saturated_upper_bound(self):
        from types import SimpleNamespace
        from benchmarks.fin_clock_lp import bracket

        system, slack = [], []
        for i in (0, 1):
            rows = np.zeros((5, 19))
            rows[:4, 4*i:4*i+4] = np.eye(4)
            rows[4, 11+CORNER] = 2.
            y = np.array([0., 0., 0., 0., 3.])
            system.extend([rows, -rows])
            slack.extend([y, -y])
        x, dual = np.zeros(20), np.zeros(20)
        x[11+CORNER], dual[9] = 1., -1.
        opt = SimpleNamespace(x=x, ineqlin=SimpleNamespace(marginals=dual))
        for part in bands():
            band = part["weight"]
            expected = 3-2*band[1]
            self.assertEqual(bracket(system, slack, [0.]*3, opt, band=band), (expected, expected))

    def test_one_span_independent_exact_solution(self):
        probe = dict(span_m=[0., .01], capacity_J_K=.1, contact_W_K=.4, lead_W_K=.2)
        rod = dict(length_m=.01, axial_W_m_K=.003, side_W_m_K=2.,
                   capacity_J_m_K=3., probes=[probe])
        tails = dict.fromkeys([0., .875, .984375, 1.])
        e = .001
        z, _, _, _, vertices, full = audited_hull(rod, .5, e, 6, tails=tails)
        self.assertEqual(full[0], tails[0.][0])
        def compare(values, bounds):
            z, vertices = values
            for p in bounds:
                # Change capacity, which affects the exact transfer.
                q = (1., p, 1.)
                weights = np.array([np.prod([u if s == t else 1-u
                                             for u, s, t in zip(q, signs, (-1, 1, -1))])
                                    for signs in product((-1, 1), repeat=3)])
                self.assertEqual(weights[CORNER], p)
                # Full-span contact couples to the exact rod average.
                s = 1j*np.pi
                loss = .02*(1-e)+.03*s*(1+(2*p-1)*e)
                expected = .4/((.4+loss)*(.6+.1*s)-.16)
                self.assertLess(abs(expected/z[0]-1-vertices[0]@weights), bounds[p][0])

        compare((z, vertices), tails)
        # The degree-6 spatial floor itself exceeds 10% of the total.
        self.assertGreater(tails[1.][0], full[0]/10)
        self.assertLess(tails[.984375][0]-tails[1.][0], (full[0]-tails[1.][0])/10)
        z, _, _, _, vertices, fine = audited_hull(rod, .5, e, 12, tails=tails)
        compare((z, vertices), tails)
        self.assertLess(tails[.984375][0], fine[0]/10)

    def test_restricted_lp_and_audit(self):
        class Probe:
            windows = np.zeros((2, 3))

            def __init__(self, z):
                self.z = z

            def evaluate(self, *args, **kwargs):
                return self.z, np.zeros((3, 3)), np.zeros(3), np.zeros(3)

        z = np.array([-1., 0., 1.])*10**6
        filters = [[Probe(z), Probe(1j*z)]]*2
        data = [np.array([-1., 0., 1., .5, 0., -.5])]*2
        hulls = [(np.zeros((2, 8)), np.zeros(2))]*2
        point = np.zeros(3)
        parts = list(bands())
        for part in parts:
            proposal = {}
            relax(filters, data, point, point, 1., audit=part, hulls=hulls, proposal=proposal,
                  check_assembly=True, project_drive=True, band=part["weight"])
            a, b = part["weight"]
            self.assertTrue(a <= proposal["weights"][CORNER] <= b)
            self.assertEqual(part["lower_uK"], 0.)
            self.assertAlmostEqual(part["upper_uK"], 0.)

        def check(c, r, row):
            row.update(parts=parts, **summarize(parts))

        result = _search(check, 1., 1, "depth")
        self.assertTrue(audit_cover(result)["covered"])
        for key, value in (("weight", [.9, .984375]), ("variance", 0.)):
            bad = deepcopy(result)
            bad["audits"][0]["parts"][1][key] = value
            with self.assertRaises(ValueError):
                audit_cover(bad)
