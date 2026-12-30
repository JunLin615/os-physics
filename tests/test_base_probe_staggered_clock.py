from fractions import Fraction as Q
import unittest

from scipy.integrate import quad

from benchmarks.base_probe_staggered_clock import impulse, move


class Clock(unittest.TestCase):
    def test_first_ramp_and_memory(self):
        t = Q(1, 500)
        self.assertEqual(impulse(t), t/2)
        # Unit ramp acceleration s/t integrated to s²/(2t).
        from math import exp
        expected = float(t)/2-.005+.005**2/float(t)*(1-exp(-200*float(t)))
        self.assertAlmostEqual(float(impulse(t, filtered=True)), expected, places=16)

    def test_chord_majorizes_actual_vector_drive(self):
        from math import hypot, exp
        from benchmarks.base_probe_staggered_bound import drive
        t = .033

        def kernel(s):
            return hypot(*drive(Q(s)))*(1-exp((s-t)/.005))

        reference = quad(kernel, 0., t, points=[.002, .005, .008, .013])[0]
        self.assertGreater(float(impulse(Q(33, 1000), filtered=True)), reference)
        with self.assertRaises(ValueError):
            impulse(Q(-1, 1000))

    def test_moving_edges_and_signs(self):
        # Enlarge the recorded rational interval slightly outwards.
        args = (Q(1284, 10**6), Q(-25, 10**9), Q(11, 1000), Q(33, 1000))
        lower, upper = Q(16679, 10**10), Q(54415, 10**9)
        result = move((lower, upper), *args, Q(50, 10**6))
        self.assertEqual(result["sign"], "positive")
        self.assertGreater(sum(map(Q, result["unfiltered_limits_m"]))*Q(50, 10**6),
                           lower*(args[-1]-args[-2]))
        self.assertEqual(move((lower, upper), *args, Q(60, 10**6))["sign"], "unresolved")
        negative = move((-upper, -lower), *args, Q(50, 10**6))
        self.assertEqual(negative["sign"], "negative")
        self.assertEqual(Q(negative["upper_m"]), -Q(result["lower_m"]))
        with self.assertRaises(ValueError):
            move((lower, upper), *args, Q(11, 1000))
