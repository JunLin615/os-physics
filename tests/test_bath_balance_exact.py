from fractions import Fraction as Q
import unittest

from benchmarks.replay_bath_balance_exact import balance, solve_rows


class Balance(unittest.TestCase):
    def test_row_scaling(self):
        a = [[Q(1, 3), Q(1, 5), Q(0)], [Q(1, 5), Q(2), Q(1, 7)],
             [Q(0), Q(1, 7), Q(3)]]
        answer = [Q(-1, 2), Q(1, 3), Q(7)]
        self.assertEqual(solve_rows([row+[sum(x*y for x, y in zip(row, answer))] for row in a]), answer)
        with self.assertRaisesRegex(ValueError, "pivot"):
            solve_rows([[Q(0), Q(1)]])

    def test_release(self):
        # 3 N applied, bulk and stop springs 2 and 4 N/m. Gap 1/2 m.
        samples = [({0: Q(1)}, Q(4), Q(1, 2))]
        k = [[Q(2)]]
        self.assertEqual(balance(k, [Q(3)], samples, [0]), Q(4, 3))
        self.assertIsNone(balance(k, [Q(3)], samples, []))
        self.assertIsNone(balance(k, [Q(1)], samples, [0]))
        self.assertEqual(balance(k, [Q(1)], samples, []), 0)

    def test_linear_heating(self):
        from benchmarks.replay_bath_balance_exact import thermal_load
        nodes = [[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]]
        material = [[int(i == j) for i in range(6)] for j in range(6)]
        for n, expected in ((12, Q(1, 24)), (30, Q(1, 40))):
            model = dict(nodes=nodes, cells=[(list(range(n)), material)])
            force = thermal_load(model, [Q(0), Q(1), Q(0), Q(0)], [Q(1)]+[Q(0)]*5)
            self.assertEqual(force[3], expected)
            self.assertEqual(sum(force.values()), 0)
