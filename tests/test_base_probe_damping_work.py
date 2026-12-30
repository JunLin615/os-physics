from collections import defaultdict
from fractions import Fraction as Q
import unittest

from benchmarks.base_probe_airy import _project, gradient, transfer
from benchmarks.base_probe_exact_residual import study


class DampingWork(unittest.TestCase):
    def test_uniaxial_optimum(self):
        # T_xx = xi-1 has mean square 4/3 and constant divergence 10/m.
        basis = transfer(0, 0, (0, 0, 0))
        stress = [[{} for _ in range(3)] for _ in range(3)]
        for (i, j, k), v in basis.items():
            if j != 3:
                stress[i][j][k+(0,)] = v
        norm = Q(16, 3)
        self.assertEqual(_project([basis], 1, False)(stress), norm**2/(norm+2))

    def test_traction_and_divergence(self):
        for i in range(3):
            for j in range(i, 3):
                field = transfer(i, j, (1, 2, 3))
                traction, divergence = defaultdict(int), defaultdict(int)
                for (a, b, k), value in field.items():
                    if b == 3:
                        divergence[a, k] -= value
                        continue
                    self.assertEqual(value, field[b, a, k])
                    for key, term in gradient({k: value}, b):
                        divergence[a, key] += term
                    for side in ((1,) if b == 0 else (-1, 1)):
                        traction[a, b, side, k[:b]+k[b+1:]] += side**k[b]*value
                self.assertFalse(any(traction.values()))
                self.assertFalse(any(divergence.values()))

    def test_decreasing_work(self):
        a, b = [study(2, 1, 1, 2, airy=1, mass_order=q) for q in (0, 1)]
        for x, y in zip(a["rows"], b["rows"], strict=True):
            self.assertGreater(Q(x["work_J_s"]), Q(y["work_J_s"]))
            self.assertEqual(x["trial_m"], y["trial_m"])
