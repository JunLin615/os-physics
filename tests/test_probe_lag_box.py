from itertools import product
import unittest

from benchmarks.probe_lag_box import request
from os_physics.probe_step import solve, fit_windows


class LagBox(unittest.TestCase):
    def test_unresolved_is_not_exclusion(self):
        self.assertTrue(solve(request())["feasible_witness"])
        self.assertTrue(solve(request(fast=[1.01, 1.02]))["excluded"])
        self.assertTrue(solve(request(slow=[1.01, 1.02]))["excluded"])
        row = solve(request(slow=[.99, 1.01]))
        self.assertFalse(row["feasible_witness"])
        self.assertFalse(row["excluded"])
        for pair in ([0., 1.], [2., 1.]):
            with self.assertRaises(ValueError):
                solve(request(slow=pair))

    def test_enclose_switched_paths_even_at_reversed_order(self):
        companion, = request()["options"]["companions"]
        def responses(box):
            return fit_windows(**companion, mean_s=.003, spread_s=.001, weight=.75,
                               lag_scales=box)["responses"]
        outer = responses([[.9, 2.], [.9, 1.1]])
        for f, s in product([.9, 1., 2.], [.9, 1., 1.1]):
            for (a, b), (x, y) in zip(outer, responses([[f, f], [s, s]])):
                self.assertLessEqual(a, x)
                self.assertLessEqual(y, b)
