import unittest

from os_physics.polynomial_exposure import temperature_duration


class Envelope(unittest.TestCase):
    def test_rate_error_reaches_interior(self):
        case = dict(times_s=[2, 4], threshold_K=320, temperature_K=dict(a=[318, 318]))
        result = temperature_duration(**case, rates_K_s=dict(a=[0, 0]), rate_error_K_s=8)
        # At rates +8 and -8 the actual curve is 322-4(t-3)^2.
        self.assertEqual(result["union"]["duration_s"], [0, 0])
        lo, hi = result["union"]["outer_duration_s"]
        self.assertEqual(lo, 0)
        self.assertGreaterEqual(hi, 2**.5)
        self.assertLess(hi-2**.5, 4e-6)
        with self.assertRaises(ValueError):
            temperature_duration(**case, rate_error_K_s=8)

    def test_linear_union(self):
        # Both ramps are hot at opposite ends of the record. Raising
        # both by 1 K creates overlap. Lowering creates a 0.5 s gap.
        case = dict(times_s=[0, .25, 1], threshold_K=320,
                    temperature_K=dict(a=[318, 319, 322], b=[322, 321, 318]))
        row = temperature_duration(**case, error_K=1)
        lo, hi = row["union"]["outer_duration_s"]
        self.assertTrue(.499997 <= lo <= .5)
        self.assertEqual(hi, 1.)
        for error in [-1, float("nan")]:
            with self.assertRaises(ValueError):
                temperature_duration(**case, error_K=error)
