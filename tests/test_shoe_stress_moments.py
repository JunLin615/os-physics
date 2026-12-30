from fractions import Fraction as Q
import math
import unittest

from benchmarks.shoe_partner_common_heat import SHOE_SHARE
from benchmarks.shoe_rate_moments import check
from benchmarks.shoe_stress_moments import conditioned, perturbation


class StressMoments(unittest.TestCase):
    def setUp(self):
        self.chord = dict(initial_Pa=[1, 0], change_Pa=[1, 0], cap_Pa=[1, 1],
                          stiffness_Pa_m=1, interval=[0, 1])
        self.row = dict(nodes=[0, 1], fraction=[0, 1], chord=self.chord,
                        work_J_m2=1., shoe_J=SHOE_SHARE, platen_J=1-SHOE_SHARE)

    def test_initial_disk(self):
        # The nominal vector is just outside. Rounding the components
        # toward zero allows a vector in the unit disk.
        s, _, _ = perturbation(dict(self.chord, initial_Pa=[.6, .8]))
        self.assertLessEqual(sum(x*x for x in s), 1)
        self.assertIsNone(perturbation(dict(self.chord, initial_Pa=[math.nextafter(1., 2.), 0])))

    def test_onset_change(self):
        # Collinear slip. Start at 1-e and advance by 1+e. First slip
        # occurs at e/(1+e) and W=1, with centroid halfway to the end.
        e = Q(1, 2**54)
        onset = e/(1+e)
        status, (span, work, _, err) = conditioned(self.row, 1., [Q(1)]*4)
        self.assertEqual(status, "overlap")
        self.assertLessEqual(work[0], 1)
        self.assertGreaterEqual(work[1], 1)
        self.assertLessEqual(span[0], (1+onset)/2)
        self.assertGreaterEqual(span[1], (1+onset)/2)
        for j in range(4):
            actual = (1+e)*(1-onset**(j+1))/(j+1)
            self.assertLessEqual(abs(actual-Q(1, j+1)), err)

    def test_direction_is_not_assumed(self):
        pulse = dict(bary=[[1, -1, 0], [0, 1, 0]], platen_yz_m=[.005, 0.],
                     offset_s=.5, step_s=1., direction=dict(time=[0., .25]))
        self.assertEqual(check(self.row, 1., pulse)["exact"], "time")
        self.assertEqual(check(self.row, 1., pulse, rounded_shear=True)["exact"], "rank_deficient")
        pulse["offset_s"] = .375
        self.assertEqual(check(self.row, 1., pulse, rounded_shear=True)["rounded"], "time")
