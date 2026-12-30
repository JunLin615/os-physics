import unittest

import mpmath as mp

from os_physics import solve
from os_physics.pulse_pair import asymmetric_pair
from test_pair_segment import model


class PairExposure(unittest.TestCase):
    @mp.workdps(70)
    def test_augmented_integrator(self):
        # Unit-width filled support forces a single constant source.
        for p, q, h in [(0, 1, 0), (2, 1, 3), (1, 1, 2), (0, 0, 0), (0, 2, .5)]:
            result = asymmetric_pair([1, 2], [p, 2*q], h, 1, [.5], [[1, 4]],
                                     [[0, 1]], [1], exposure_s=[.25, .75])
            def propagate(source, integrate, dt, state):
                matrix = mp.matrix([[-p-h, h, source, 0], [h/2, -q-h/2, 2*source, 0],
                                    [0]*4, [integrate, -integrate, 0, 0]])
                return mp.expm(matrix*dt) @ state
            x = propagate(1, 0, 1, mp.matrix([0, 0, 1, 0]))
            end = x[0]-x[1]
            x = propagate(0, 0, .25, x)
            x = propagate(0, 1, .5, x)
            lo, hi = result["exposure_difference_K"]
            self.assertTrue(lo <= x[3]*2 <= hi, (p, q, h, lo, x[3]*2, hi))

            lo, hi = result["exposure_minus_end_K"]
            self.assertTrue(lo <= x[3]*2-end <= hi)

    def test_common_waveform(self):
        case = model()
        case["pair_reference"]["exposure_s"] = [0, .001]
        row = solve(case)["pair_reference"]
        lo, hi = row["exposure_minus_end_K"]
        self.assertGreater(lo, 0)
        self.assertLess(hi, .0001)
        self.assertLess(row["exposure_difference_K"][0], row["modal_difference_K"][1])

    def test_installed(self):
        case = model()
        case["pair_reference"]["exposure_s"] = [1, 2]
        row = solve(case)["pair_reference"]
        self.assertGreater(row["exposure_difference_K"][0], row["modal_difference_K"][1])

    def test_invalid(self):
        for span in ([], [.2], [-1, 0], [1, 1], [2, 1], [True, 2], None):
            case = model()
            case["pair_reference"]["exposure_s"] = span
            with self.assertRaises(ValueError):
                solve(case)
