import json
from pathlib import Path
import unittest

from os_physics import solve
from os_physics.pair_work import _capacity


class PairWork(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/pair_work.json").read_text())

    def test_constant_pressure(self):
        # Spring reaches 1 Pa after 1/8 m. Sliding at 1 Pa thereafter.
        out = solve(self.case)
        self.assertEqual(out["work_J_m2"], .75-.125)
        self.assertEqual(out["trace_loss_J_m2"], out["work_J_m2"])
        self.assertEqual(out["above_J_m2"], [.375]*2)
        self.assertEqual([b["work_J_m2"] for b in out["bins"]], [.0625]+[.1875]*3)
        self.assertEqual(out["over_capacity"], 0)
        self.assertEqual(out["full_span_over"], 0)

    def test_partial_and_refined(self):
        coarse, fine = (solve(dict(self.case, bins=n, pair_limit_m=.5625)) for n in (2, 4))
        self.assertEqual(coarse["above_J_m2"], [0., .375])
        self.assertEqual(fine["above_J_m2"], [.1875]*2)
        self.assertEqual(coarse["bins"][1]["pieces"][0]["loaded_offset"], "unresolved")

    def test_reversal_remembers_previous_leg(self):
        point = self.case["point_xyz_m"]
        plate = self.case["platen_xyz_m"]
        point.append(point[0])
        plate.append(plate[0])
        out = solve(self.case)
        # Reverse by 2/8 m before slipping again. Only 1/8 m still above limit.
        self.assertEqual(out["work_J_m2"], .5)
        self.assertEqual(out["above_J_m2"], [.125]*2)

    def test_exact_full_span(self):
        chord = dict(cap_Pa=[1, 1], change_Pa=[3, 4], interval=[.25, .75], stiffness_Pa_m=2)
        self.assertFalse(_capacity(1.25, chord))
        self.assertTrue(_capacity(1.2500000000000002, chord))

    def test_no_contact_and_bad_input(self):
        for p in self.case["point_xyz_m"]:
            p[0] = -1.
        self.assertEqual(solve(self.case)["above_J_m2"], [0., 0.])
        for overrides in (dict(depth=True), dict(pair_limit_m=0), dict(bins=0)):
            with self.assertRaises(ValueError):
                solve(dict(self.case, **overrides))

    def test_exact_disk_storage(self):
        from fractions import Fraction as Q
        from math import hypot
        self.case.update(point_xyz_m=[[.125,0,0],[.125,.375,.5]], point_reference_yz_m=[0,0],
                         kt_Pa_m=16.)
        old = solve(self.case)
        new = solve(dict(self.case, disk_storage=True))
        def checks(r):
            return [p["stroke_check"]["status"] for b in r["bins"] for p in b["pieces"]]
        self.assertIn("outside_initial_disk", checks(old))
        self.assertNotIn("outside_initial_disk", checks(new))
        self.assertNotIn("storage_changes", old)
        self.assertTrue(new["storage_changes"])
        for c in new["storage_changes"]:
            raw, stored = c["raw_Pa"], c["stored_Pa"]
            before = sum(Q(x)**2 for x in raw)
            after = sum(Q(x)**2 for x in stored)
            self.assertEqual(hypot(*raw), c["cap_Pa"])
            self.assertGreater(before, Q(c["cap_Pa"])**2)
            self.assertLessEqual(after, Q(c["cap_Pa"])**2)
            self.assertEqual(float((before-after)/32), c["removed_storage_J_m2"])
        self.assertAlmostEqual(new["work_J_m2"], .625-1/16)
        with self.assertRaises(ValueError):
            solve(dict(self.case, disk_storage=1))
