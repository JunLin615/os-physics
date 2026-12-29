import unittest
from itertools import product

from benchmarks.tank_design import patterns
from benchmarks.tank_windows import witness


class Excursions(unittest.TestCase):
    def test_exhaustive(self):
        # Independently enumerate all ternary strings, with constant
        # law inside each nonzero run and at least one zero between runs.
        active = [0, 4, 5, 6, 10, 11, 12]
        for runs in (1, 2):
            seen = []
            for groups, drops in patterns(active, runs):
                signal = dict()
                for group, drop in zip(groups, drops):
                    signal.update(dict.fromkeys(group, 1 if drop else 2))
                seen.append(tuple(signal.get(i, 0) for i in active))
            expected = []
            for row in product(range(3), repeat=len(active)):
                pairs = list(zip((0,)+row, row))
                if (sum(a == 0 and b != 0 for a, b in pairs) == runs
                        and all(a == b or not a*b for a, b in pairs)):
                    expected.append(row)
            self.assertCountEqual(seen, expected)
        with self.assertRaises(ValueError):
            list(patterns(active, 3))

    def test_two_gaps(self):
        # Each isolated unit pulse needs a full second of dead time.
        data = [0., 1., 0., 0., 1., 0.]
        self.assertIsNone(witness(data, 1., 0., 0., 1.99))
        self.assertEqual(witness(data, 1., 0., 0., 2.)["required_s"], 1.)
