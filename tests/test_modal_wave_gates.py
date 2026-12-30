from fractions import Fraction as Q
import math
import unittest

from os_physics.modal_wave_gates import waveform_gates


def wave(times, values, errors):
    return dict(times_s=times, samples_m=[(v, v) for v in values], interpolation_m=errors)


class WaveGates(unittest.TestCase):
    def test_exact_parabolic_area(self):
        # y=t ± 4t(1-t), [0,1/2] mean is 1/4 ± 2/3.
        w = wave([0, 1], [0, 1], [1])
        v = wave([0, .25, 1], [0, .5, 2], [0, 0])
        result = waveform_gates([w, v], [-2, 1], [(0, .5), (.5, 1)], [[1, 0], [1, 1]])
        self.assertEqual(result, [(-Q(4, 3), Q(4, 3)), (-Q(8, 3), Q(8, 3))])

    def test_overlap_cancels(self):
        w = wave([0, 1, 2, 3], [0, 0, 0, 0], [0, 100, 0])
        result = waveform_gates([w], [1], [(0, 2), (1, 3)], [[1, -1], [0, -1]])
        self.assertEqual(result, [(0, 0), (-Q(100, 3), Q(100, 3))])

    def test_adjacent_binary_labels(self):
        w = wave([0, 2], [0, 2], [0])
        gate = (1., math.nextafter(1., 2.))
        exact = waveform_gates([w], [1], [gate], [[1]])
        self.assertEqual(exact, [(1+Q(1, 2**53),)*2])
        span = waveform_gates([w], [1], [gate], [[1]], offset_s=(-.5, .5))
        self.assertEqual(span, [(Q(1, 2), Q(3, 2)+Q(1, 2**52))])

    def test_moving_overlapping_windows(self):
        w = wave([0, 2, 4], [0, 4, 16], [1, 1])
        # y=t² follows the exact lower envelope. Its mean scales quadratically.
        lo, hi = waveform_gates([w], [1], [(0, 2), (1, 3)], [[-1, 1]],
                                rate=(.875, 1.125), offset_s=(0, .125))[0]
        for i in range(9):
            for j in range(9):
                r, d = Q(28+i, 32), Q(j, 64)
                y = 3*r*r+2*r*d
                self.assertLessEqual(lo, y)
                self.assertGreaterEqual(hi, y)

    def test_shared_cut(self):
        # Integrating t over translated unit gates leaves only clock rate.
        w = wave([0, 5], [0, 5], [0])
        args = ([w], [1], [(0, 1), (1, 2)], [[-1, 1]])
        clock = dict(rate=(.875, 1.125), offset_s=(0, .5))
        one, = waveform_gates(*args, **clock)
        many, = waveform_gates(*args, **clock, divisions=4)
        self.assertLess(one[0], many[0])
        self.assertLess(many[1], one[1])
        self.assertLessEqual(many[0], .875)
        self.assertGreaterEqual(many[1], 1.125)
        with self.assertRaises(ValueError):
            waveform_gates(*args, divisions=0)

    def test_bad_windows(self):
        w = wave([0, 1], [0, 1], [0])
        for gate in [(1, 1), (1, 0), (-1, 1), (0, 2)]:
            with self.assertRaises(ValueError):
                waveform_gates([w], [1], [gate], [[1]])
        with self.assertRaises(ValueError):
            waveform_gates([w], [1], [(0, 1)], [[1, 2]])

    def test_point_and_space(self):
        import numpy as np
        from benchmarks.base_probe_signed_space import point, study

        # x=200 mm makes each axial Pj+P(j+1) equal two.
        # y=75 mm gives P1=.5, z=25 mm gives P2=-.125.
        row = point(2, (75, 25), [0, .8, .6]).reshape(3, 4, 3, 3)
        np.testing.assert_allclose(row[:, :, 1, 2], np.repeat([[0], [-.1], [-.075]], 4, axis=1))
        out = study(1)
        self.assertEqual(out["counts"], [24])
        self.assertLess(max(map(abs, out["long_expm_minus_residues_pm"])), .001)
