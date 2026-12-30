from fractions import Fraction as Q
import unittest

from benchmarks.shoe_work_rates import limits, minimum, profile


def stroke(initial, work, *, fraction=(0, 1), interval=(0, 1), piece=0):
    return dict(piece=piece, source_bin=1, shoe_yz_m=[.1, .3], nodes=[1, 2, 3],
                fraction=fraction, shoe_J=work, platen_J=0, work_J_m2=work,
                chord=dict(cap_Pa=[1, 1], stiffness_Pa_m=1, initial_Pa=[initial, 0],
                           change_Pa=[4, 0], interval=interval))


class Rates(unittest.TestCase):
    def test_crossing(self):
        a = [(Q(), Q(1), Q(), Q(4))]
        b = [(Q(), Q(1), Q(2), Q())]
        self.assertEqual(minimum(a, b), Q(2, 3))
        self.assertEqual(minimum(b, a, stop=Q(1, 4)), Q(1, 8))

    def test_inherited(self):
        # At cap opposite to motion, 2 Pa of the 4 Pa ramp goes to unloading.
        reverse = stroke(-1, 2)
        early = stroke(1, 2, fraction=(0, .5), interval=(0, .5))
        self.assertEqual(limits([reverse], [early], 0)["common_J"], 2)
        for n in (1, 8):
            result = limits([reverse], [early], n)
            self.assertEqual(result["common_J"], 0)
            self.assertEqual(result["reference_flags"], {})
            self.assertEqual(result["trial_flags"], {})
            self.assertEqual(limits([reverse], [reverse], n)["common_J"], 2)

    def test_turning_direction(self):
        # With unit cap and orthogonal incoming stress, dW/dt = 4 tanh(4t).
        import math
        row = stroke(0, 4)
        row["chord"]["initial_Pa"] = [0, 1]
        exact = math.log(math.cosh(4))
        free, coarse, fine = [limits([row], [row], n)["common_J"] for n in (0, 1, 8)]
        self.assertLessEqual(coarse, free)
        self.assertLess(fine, coarse)
        self.assertGreaterEqual(fine, exact)

    def test_work_and_duration_scaling(self):
        row = stroke(1, 1, fraction=(.5, .625), interval=(.25, .5))
        row.update(shoe_J=.25, platen_J=.125)
        self.assertEqual(profile(row, 1), ([(.5, .625, 3, 3)], "within"))

    def test_flags_and_fallback(self):
        result = limits([stroke(2, 4)], [stroke(-1, 4)], 1)
        self.assertEqual(result["reference_flags"], {"outside_initial_disk": [0]})
        self.assertEqual(result["trial_flags"], {"above": [0]})
        self.assertEqual(result["common_J"], 2)
        self.assertEqual(result["trial_only_J"], 2)
        self.assertEqual(profile(stroke(1, 1), 8)[1], "below")
        self.assertEqual(profile(stroke(1, 5), 0)[1], "above")

    def test_invalid(self):
        for row in (stroke(1, 0), stroke(1, 4, fraction=(.5, .5))):
            with self.assertRaises(ValueError):
                profile(row, 1)
