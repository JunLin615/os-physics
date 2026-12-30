from fractions import Fraction as Q
import itertools
import unittest

from benchmarks.shoe_transport import _compact
from benchmarks.shoe_unmatched import minimum
from benchmarks.shoe_work_overlap import _flow


class Compact(unittest.TestCase):
    def test_costs_and_competition(self):
        a, b, c, d = (0, 0), (0, 1), (1, 0), (1, 1)
        whole = {("source", a): 1, ("source", b): 1, (c, "sink"): 1, (d, "sink"): 1}
        graph = dict(whole)
        edges = set()
        # Two private a->c paths and one shared slot. Each private path
        # has a bottleneck outside the pair arc, on opposite sides.
        for i, j, k, u, v in ((a,c,0,1,4), (a,c,1,4,1),
                              (a,c,2,3,3), (b,c,2,3,3), (a,d,2,3,3)):
            x, y = (i, k), (j, k)
            graph[i, x], graph[x, y], graph[y, j] = Q(u, 4), Q(1), Q(v, 4)
            edges.add((x, y))
        reduced, pairs = _compact(whole, graph, edges)
        self.assertEqual(len(pairs), 4)
        optimum = _flow(graph)[0]
        self.assertEqual(optimum, Q(7, 4))
        self.assertEqual(_flow(reduced)[0], optimum)
        for flags in itertools.product((0, 1), repeat=3):
            marked = {p for p, f in zip(((a,c), (b,c), (a,d)), flags) if f}

            def cost(net, arcs):
                chosen = {e for e in arcs if (e[0][0], e[1][0]) in marked}
                return minimum(net, chosen, optimum)
            self.assertEqual(cost(graph, edges), cost(reduced, pairs))
