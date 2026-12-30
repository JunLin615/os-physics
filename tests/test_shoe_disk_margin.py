from fractions import Fraction as Q
import math
import unittest

from benchmarks.shoe_disk_margin import margin, summarize
from benchmarks.shoe_work_shared import disk


def stroke(x, y, a=1., k=2.):
    return dict(initial_Pa=[x, y], cap_Pa=[a, a], stiffness_Pa_m=k)


class DiskMargin(unittest.TestCase):
    def test_adjacent_close_at_midpoint(self):
        x = math.nextafter(1., math.inf)
        result = margin(stroke(-x, 0.))
        for name in ("stress_only", "cap_only", "joint"):
            target = 1 if name == "joint" else 2
            self.assertEqual(result[name]["excluded"], target > 1)
            self.assertEqual(result[name]["minimum_scale"][1], target)
        exact = (Q(x)**2-1)/4
        lo, hi = result["excess_storage_J_m2"]
        self.assertLessEqual(lo, exact)
        self.assertGreaterEqual(hi, exact)

    def test_corner_and_symmetry(self):
        for x, y in ((.6, .8), (1., 1e-7), (1., 1e-10)):
            item = stroke(x, y)
            out = margin(item)
            self.assertEqual(out, margin(stroke(-y, x)))
            self.assertEqual(out["joint"]["excluded"], disk(dict(chord=item)) == "excluded")
            for name in ("stress_only", "cap_only"):
                self.assertLessEqual(out["joint"]["minimum_scale"][1],
                                     out[name]["minimum_scale"][1])

    def test_separate_causes(self):
        a = margin(stroke(math.nextafter(.6, 1.), .8))
        self.assertTrue(a["stress_only"]["excluded"])
        self.assertFalse(a["cap_only"]["excluded"])
        b = margin(stroke(math.nextafter(1., 2.), math.nextafter(.75, 0.), a=1.25))
        self.assertFalse(b["stress_only"]["excluded"])
        # The margin is positive even though the reported lower endpoint is one.
        self.assertTrue(b["cap_only"]["excluded"])
        self.assertEqual(b["cap_only"]["minimum_scale"][0], 1.)

    def test_zero_cap(self):
        value = margin(stroke(math.ulp(0.), 0., a=0.))
        self.assertEqual(value["joint"]["minimum_scale"][1], 1)
        self.assertEqual(value["excess_storage_J_m2"], [0., math.ulp(0.)])

    def test_admissible_and_invalid(self):
        self.assertIsNone(margin(stroke(1., 0.)))
        self.assertEqual(summarize([dict(piece=2, chord=stroke(0., 0.))])["outside"], 0)
        for chord in (stroke(1, 0, -1), stroke(1, 0, k=0), stroke(math.inf, 1)):
            with self.assertRaises(ValueError):
                margin(chord)
