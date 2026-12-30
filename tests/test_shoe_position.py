from fractions import Fraction as Q
import unittest

from benchmarks.shoe_position import audit


class Position(unittest.TestCase):
    def sample(self, center, y, when):
        row = dict(piece=7, shoe_J=1., platen_J=2., nodes=[0, 1], fraction=[0., 1.])
        pulse = dict(platen_yz_m=[y, 0.], direction=dict(time=when, centre=center),
                     bary=[[1, -1, 0], [0, 1, 0]])
        return audit([row], [pulse])

    def test_no_float(self):
        t = Q(1, 3)
        result = self.sample([1-t, t], .01/3, [t, t])
        self.assertEqual(result["no_binary64_y"], [7])
        self.assertEqual(result["nearest_change_m"], {})
        self.assertFalse(result["normalized"]["outside"])
        self.assertEqual(result["stored"]["outside"], [7])

    def test_normalization(self):
        result = self.sample([1, 1], .01, [.5, .5])
        self.assertEqual(result["center"]["outside"], [7])
        self.assertFalse(result["normalized"]["outside"])
        self.assertEqual(result["normalized"]["change_J_m"], -3*Q(.005))
        self.assertEqual(result["nearest_change_m"], {7: -Q(.005)})

    def test_clip(self):
        result = self.sample([2, -1], 0., [0., 1.])
        self.assertEqual(result["center"]["outside"], [7])
        self.assertEqual(result["clipped"]["max_change_m"], Q(.01))
        self.assertFalse(result["stored"]["outside"])
