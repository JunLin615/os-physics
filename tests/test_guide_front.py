from fractions import Fraction as Q
import unittest

from os_physics.guide_front import evaluate
from benchmarks.guide_front import compare
from benchmarks.guide_relaxation import study


class Front(unittest.TestCase):
    def test_closed_and_tangent(self):
        for h in (0, 1, 2):
            r = evaluate(2, 3, 2, [[h, h]]*2, 1)
            self.assertEqual(r["area_m2"], (4*int(h > 1),)*2)
            self.assertEqual(r["energy_J"], (6*max(0, h-1)**2,)*2)
            self.assertEqual(r["force_N"], (12*max(0, h-1),)*2)

    def test_hidden_half(self):
        trace = [[0, 0], [1, 1]]
        r = evaluate(1, 1, 1, trace, .5, depth=1)
        self.assertEqual(r["pixel_force_N"], 0)
        self.assertEqual(r["area_m2"], (Q(1, 2),)*2)
        self.assertEqual(r["force_N"], (Q(1, 8),)*2)
        self.assertEqual(r["energy_J"], (Q(1, 48),)*2)

    def test_nested(self):
        # u=yz. Partial contact has a curved front.
        r = [evaluate(1, 1, 2, [[0, 0], [0, 1]], .25, depth=d) for d in range(3)]
        for name in ("area_m2", "force_N", "energy_J"):
            for a, b in zip(r, r[1:]):
                self.assertLessEqual(a[name][0], b[name][0])
                self.assertLessEqual(b[name][0], b[name][1])
                self.assertLessEqual(b[name][1], a[name][1])

    def test_opposed(self):
        a, b = (compare(study(4, 0, slope, 2, 2), 1) for slope in (16, -16))
        self.assertEqual(a["faces"], b["faces"][::-1])
        self.assertGreater(a["force_radius_N"], 0)
        self.assertEqual(compare(study(4, 1, 0, 2, 2), 1)["force_radius_N"], 0)

    def test_cubic_orientation(self):
        # One cubic end mode is odd about the midline. Swapping the
        # two linear hats changes their cross term in the energy.
        trace = [[0]*4 for _ in range(4)]
        trace[1][:2] = [1, 1]
        trace[3][:2] = [Q(1, 16)]*2
        r = evaluate(1, 1, 2, trace, -1)
        from benchmarks.guide_ritz_errors import _grams
        gram = _grams(Q(1))[0][0]
        p = [1, 2, 0, Q(1, 16)]
        value = sum(u*v*gram[i, j] for i, u in enumerate(p) for j, v in enumerate(p))/2
        self.assertEqual(r["energy_J"], (value, value))

    def test_quartic_moments(self):
        from os_physics.guide_front import generalized
        # 2 + P4 - P2 >= 0. Mapped Legendre orthogonality gives
        # mean square of the bubble 1/9 + 1/5.
        trace = [[0]*5 for _ in range(5)]
        for i, value in ((0, 2), (1, 2), (4, 1)):
            trace[i][:2] = [value]*2
        result = evaluate(1, 1, 3, trace, 0, depth=2)
        self.assertEqual(result["force_N"], (2,)*2)
        self.assertEqual(result["energy_J"], (2+Q(7, 45),)*2)
        forces = generalized(1, 1, 3, trace, 0, depth=2)
        self.assertEqual(forces[20], (Q(7, 45),)*2)
        self.assertEqual(forces[24], (0, 0))
