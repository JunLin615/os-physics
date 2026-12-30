from fractions import Fraction as Q
import unittest

from benchmarks.shoe_joint_hull import _controls
from benchmarks.shoe_rate_moments import check, classify, envelope
from benchmarks.shoe_partner_common_heat import SHOE_SHARE


class RateMoments(unittest.TestCase):
    def test_piece_fraction_and_ramp(self):
        # On the latter half of the chord the radius is 1+s in local time.
        chord = dict(interval=[.5, 1.], cap_Pa=[0, 2], stiffness_Pa_m=2)
        bounds = envelope(chord, (Q(3, 2), Q(3, 2)), [(Q(1, 2), Q(1), Q(4), Q(4))],
                          (Q(2), Q(2)))
        expected = [(Q(1, j+1)+Q(1, j+2))/3 for j in range(4)]
        self.assertEqual(bounds, (expected, expected))

    def test_bounded_density(self):
        # D=1+s². Use probability density 3D/4 so dμ/D is uniform.
        columns = _controls([[1, -1, 0], [0, 1, 0], [0, 0, 1]],
                            [(0, 0), (1, 0), (0, 1)], (0, 1))
        band = ([Q()]*4, [Q(1, i+1) for i in range(4)])
        self.assertEqual(classify(columns, (Q(9, 16),)*2, [[Q(3, 8)], [Q(1, 4)]], band),
                         "unresolved")
        # A valid point mass at s=1/2 is impossible under the upper rate.
        atom = [[Q(2, 5)], [Q(1, 5)]]
        self.assertEqual(classify(columns, (Q(1, 2),)*2, atom, band), "rate")
        self.assertEqual(classify(columns, (Q(1, 2),)*2, [[0], [0]], band), "moment")

    def test_stored_offset(self):
        chord = dict(initial_Pa=[1, 0], change_Pa=[1, 0], cap_Pa=[1, 1],
                     stiffness_Pa_m=1, interval=[0, 1])
        row = dict(nodes=[0, 1], fraction=[.25, .75], chord=chord, work_J_m2=1.,
                   shoe_J=SHOE_SHARE, platen_J=1-SHOE_SHARE)
        pulse = dict(bary=[[1, -1, 0], [0, 1, 0]], platen_yz_m=[.005, 0.],
                     offset_s=.25, step_s=1., direction=dict(time=[0., 1.]))
        self.assertEqual(check(row, 1., pulse), dict(
            exact="time", rounded="time", free_offset="rank_deficient"))
        self.assertEqual(check(row, 1., dict(pulse, offset_s=.5))["exact"], "rank_deficient")
        with self.assertRaises(ValueError):
            check(row, 2., pulse)
