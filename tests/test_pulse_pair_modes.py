from itertools import product
import unittest
import mpmath as mp

from os_physics.pulse_pair import asymmetric_pair


class TwoRates(unittest.TestCase):
    @mp.workdps(70)
    def test_independent_exponentials(self):
        for p, q in [(1, 3), (2, 0), (0, 1)]:
            for h in [0., .5, 2.]:
                # Exact dyadic inputs. Propagate each constant power slot
                # with an augmented exponential, including singular losses.
                matrices = [mp.expm(mp.matrix([[-p-h, h, x], [h/2, -q-h/2, y],
                                               [0, 0, 0]])/8)
                            for x, y in [(0, 0), (4, 0), (0, 4)]]
                for shared in [False, True]:
                    result = asymmetric_pair([1, 2], [p, 2*q], h, 1, [.25, .75],
                                             [[1, 0], [0, 2]], [[0, .5], [.5, 1]],
                                             [4, 4], shared=shared)
                    lo, hi = result["modal_difference_K"]
                    a, b = result["end_difference_K"]
                    self.assertTrue(a <= lo <= hi <= b)
                    for i, j in product([0, 1], repeat=2):
                        if shared and i != j:
                            continue
                        x = mp.matrix([0, 0, 1])
                        for step in range(8):
                            active = (step%4 in (1, 2)) == bool(i if step < 4 else j)
                            x = matrices[(1+step//4) if active else 0] @ x
                        self.assertTrue(lo <= x[0]-x[1] <= hi, (p, q, h, i, j, result, x))

    def test_near_double_rate(self):
        out = asymmetric_pair([1, 1], [0, 1e-30], 0, 1, [.5], [[1, 0]], [[0, 1]], [2])
        self.assertEqual(out["modal_difference_K"], out["end_difference_K"])
