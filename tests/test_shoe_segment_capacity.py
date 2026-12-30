import math
import unittest

from benchmarks.shoe_segment_capacity import exceeds, study
from benchmarks.shoe_partner_square import motion


class Capacity(unittest.TestCase):
    def test_radical_and_cut(self):
        chord = dict(cap_Pa=[2., 4.], interval=[0., 1.], change_Pa=[3., 4.],
                     onset=.5, stiffness_Pa_m=3.)
        for active, bound in ((False, 3.), (True, 1.75)):
            self.assertFalse(exceeds(bound, chord, active=active))
            self.assertTrue(exceeds(math.nextafter(bound, math.inf), chord, active=active))
        chord.update(cap_Pa=[2., 0.], change_Pa=[0., 0.], stiffness_Pa_m=1.)
        self.assertFalse(exceeds(2., chord, active=False))
        self.assertTrue(exceeds(2., chord, active=True))

    def test_partition(self):
        result = study(motion(.002, "reset"), bins=2, strip_order=1)
        self.assertGreater(result["total_J"], 0.)
        self.assertEqual(sum(x["count"] for x in result["groups"]), result["pieces"])
        for row in result["groups"]:
            self.assertFalse(row["full_over"] and not row["active_over"])
