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

    def test_cumulative_cancellation(self):
        from fractions import Fraction
        from benchmarks.shoe_segment_capacity import rounding, excess_box
        # Difference 1 exceeds a cap one binary ulp below 1. At 2^50
        # the same difference can be explained by rounding two large totals.
        chord = dict(cap_Pa=[1., 1.], interval=[0., 1.],
                     change_Pa=[math.nextafter(1., 0.), 0.], stiffness_Pa_m=1.,
                     cumulative_J_m2=[2.**50, 2.**50+1])
        self.assertEqual(rounding(1., chord), (True, False))
        chord["cumulative_J_m2"] = [0., 1.]
        self.assertEqual(rounding(1., chord), (True, True))
        lo, hi = excess_box(1., Fraction(1, 8), chord)
        self.assertLessEqual(lo, 1 << 124)
        self.assertGreaterEqual(hi, 1 << 124)
        self.assertLessEqual(hi-lo, 1 << 18)

    def test_piece_evidence(self):
        from benchmarks.shoe_partner_rebalance import weighted_snapshots, study as rebalance
        settings = dict(depth=(2,2),plane=1,plate_plane=1,bins=2,
                        allocation=2,strip_order=1,cuts_m=())
        rows = motion(.002,"reset")
        old = weighted_snapshots(rows,settings,segment_pulses=True)[-1]
        new = weighted_snapshots(rows,settings,segment_pulses=True,capacity_audit=True)[-1]
        report = new.pop("capacity_audit")
        self.assertEqual(old,new)
        records = report["records"]
        self.assertEqual([r["piece"] for r in records],list(range(old["pieces"])))
        self.assertEqual(sum(r["original"]=="over" for r in records),old["over_capacity"])
        for key in ("over_after_work_rounding","over_after_cumulative_rounding"):
            self.assertEqual(sum(r[key] for r in records),report[key])
        for row in records:
            self.assertEqual(row["full_over"],exceeds(row["work_J_m2"],row["chord"],active=False))
        with self.assertRaisesRegex(ValueError,"segment pulses"):
            rebalance([],capacity_audit=True)
