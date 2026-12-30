from types import SimpleNamespace
import unittest

import numpy as np

from benchmarks.fin_clock_lp import bracket
from benchmarks.fin_clock_material import compare


class ClockLP(unittest.TestCase):
    def test_signed_rows_and_simplex(self):
        for count in (11, 19):
            system = []
            slack = []
            for i in (0, 1):
                rows = np.zeros((5, count))
                rows[:4, 4*i:4*i+4] = np.eye(4)
                rows[4, 8] = 1.
                if count > 11:
                    rows[4, 11] = 2.
                rhs = np.array([0., 0., 0., 0., 5.])
                system.extend([rows, -rows])
                slack.extend([rhs, -rhs])
            # Deliberately violate the box, simplex, dual normalization
            # and stationarity on unbounded variables.
            x = np.zeros(count+1)
            x[8] = 3.
            if count > 11:
                x[11:13] = 6., -1.
            marginals = np.zeros(20)
            marginals[5:10] = [1., 2., 3., 4., -7.]
            proposal = SimpleNamespace(x=x, ineqlin=SimpleNamespace(marginals=marginals))
            exact = 4.5 if count == 11 else 2.5
            bounds = bracket(system, slack, [.5, 0., 0.], proposal)
            self.assertEqual(bounds, (exact, exact))
            marginals[:] = 0.
            self.assertEqual(bracket(system, slack, [.5, 0., 0.], proposal), (0., exact))
            system[1][0, 0] = 1.
            with self.assertRaises(ValueError):
                bracket(system, slack, [.5, 0., 0.], proposal)

    def test_checked_leaves(self):
        result = compare(1e-5, coherent=True, check_lp=True)["generated"]
        self.assertEqual(result["pending"], 0)
        self.assertEqual(result["visited"], len(result["audits"]))
        leaves = []
        for row in result["audits"]:
            self.assertLessEqual(row["lower_uK"], row["upper_uK"])
            self.assertLess(row["upper_uK"]-row["lower_uK"], 1e-5)
            if row["lower_uK"] > result["limit_uK"]+1e-6:
                leaves.append(row["lower_uK"])
        self.assertEqual(leaves, [x["lp_uK"] for x in result["leaves"]])
        self.assertGreater(min(leaves), 1.002)
