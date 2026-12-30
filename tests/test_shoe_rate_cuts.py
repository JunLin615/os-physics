from fractions import Fraction as Q
import unittest

from benchmarks.shoe_rate_cuts import crossings
from benchmarks.shoe_transport import transport


class RateCuts(unittest.TestCase):
    def test_hidden_middle_cut(self):
        a, b, c, d = (0, 0), (0, 1), (1, 0), (1, 1)
        # min(1,3t)+min(1,3-3t) has a flat middle portion.
        rates = {a: (1, 1), b: (1, 1), c: (0, 3), d: (3, 0)}
        self.assertEqual(crossings(rates, {(a, c), (b, d)}), {Q(1, 3), Q(2, 3)})
        self.assertEqual(crossings(rates, {(a, c), (b, d), (a, d), (b, c)}), set())

    def test_aggregate_rate_and_whole_budget(self):
        row = dict(piece=0, fraction=[0, 1], nodes=[0], bary=[[1, 0, 0]], source_bin=0,
                   shoe_yz_m=[0, 0], shoe_J=1, platen_J=0, rate=[(0, 1, 1, 1)])
        right = [dict(row, piece=i, rate=[(0, 1, 0, 1)]) for i in range(3)]
        self.assertGreater(transport([row], right, 0, 0, subdivisions=2)["unresolved_upper_J"], 0)
        witness = []
        out = transport([row], right, 0, 0, subdivisions=2, rate_cuts=True, witness=witness)
        self.assertEqual(out["unresolved_upper_J"], 0)
        self.assertIn("1/3", [x for r in witness for x in r["fraction"]])
        self.assertLessEqual(out["matched_J"][0], Q(5, 6))
        self.assertGreaterEqual(out["matched_J"][1], Q(5, 6))
        half = transport([dict(row, shoe_J=.5)], right, 0, 0, rate_cuts=True)
        self.assertEqual(half["matched_J"], [.5, .5])

    def test_every_two_by_two_graph(self):
        from itertools import combinations, product
        vertices = [(0, 0), (0, 1), (1, 0), (1, 1)]
        rates = dict(zip(vertices, [(0, 5), (4, 1), (4, 0), (1, 7)]))
        pairs = list(product(vertices[:2], vertices[2:]))
        for mask in range(16):
            edges = {edge for i, edge in enumerate(pairs) if mask & (1 << i)}
            lines = set()
            for flags in product((False, True), repeat=4):
                cover = {v for v, keep in zip(vertices, flags) if keep}
                if all(a in cover or b in cover for a, b in edges):
                    lines.add(tuple(sum(rates[v][j] for v in cover) for j in range(2)))
            expected = set()
            for (a, b), (c, d) in combinations(lines, 2):
                if (a-c)*(b-d) < 0:
                    x = Q(c-a, c-a+b-d)
                    if a*(1-x)+b*x == min(u*(1-x)+v*x for u, v in lines):
                        expected.add(x)
            self.assertEqual(crossings(rates, edges), expected)

    def test_simultaneous_opposite_switches(self):
        # At t=1/2 both middle pairs tie. Selecting both constant supplies
        # yields a line active at this one instant but on neither open side.
        rates, pairs = {}, set()
        for j, limit in enumerate((.25, .25, .5, .5)):
            rates[0, j] = (limit, limit)
            rates[1, j] = (j % 2, 1-j % 2)
            pairs.add(((0, j), (1, j)))
        self.assertEqual(crossings(rates, pairs), {Q(1, 4), Q(1, 2), Q(3, 4)})
