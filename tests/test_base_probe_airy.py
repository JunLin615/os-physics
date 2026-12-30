from collections import defaultdict
from fractions import Fraction as Q
import unittest

from benchmarks.base_probe_airy import airy, dual, gradient, reduction
from benchmarks.base_probe_exact_residual import study


class Airy(unittest.TestCase):
    def test_identity_and_tractions(self):
        for i, j in ((0, 1), (0, 2), (1, 2)):
            field = airy(i, j, (1, 2, 3))
            divergence = defaultdict(int)
            traction = defaultdict(int)
            for (a, b, k), value in field.items():
                self.assertEqual(value, field[b, a, k])
                for key, term in gradient({k: value}, b):
                    divergence[a, key] += term
                for side in ((1,) if b == 0 else (-1, 1)):
                    traction[a, b, side, k[:b]+k[b+1:]] += side**k[b]*value
            self.assertFalse(any(divergence.values()))
            self.assertFalse(any(traction.values()))

    def test_project_combination_exactly(self):
        field = defaultdict(int)
        stress = [[{} for _ in range(3)] for _ in range(3)]
        for a, b, scale in ((0, 2, 7), (1, 2, -2)):
            for key, v in airy(a, b, (0, 0, 0)).items():
                field[key] += scale*v
        for (i, j, k), value in field.items():
            stress[i][j][k+(2,)] = value
        expected = sum(v*field[k] for k, v in dual(field).items())/5
        self.assertGreater(expected, 0)
        self.assertEqual(reduction(2)(stress), expected)

    def test_smaller_work_same_trial(self):
        base = study(2, 1, 1, 2)
        corrected = study(2, 1, 1, 2, airy=1)
        for a, b in zip(base["rows"], corrected["rows"], strict=True):
            self.assertEqual(a["trial_m"], b["trial_m"])
            self.assertGreater(Q(a["work_J_s"]), Q(b["work_J_s"]))
