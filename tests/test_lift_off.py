import unittest

import numpy as np

from os_physics import examples, posts, import_contact


class GuidedSeats(unittest.TestCase):
    def test_unload(self):
        r = examples.solve("analysis/lift_off")
        h = r["mount"]["result"]["history"]
        self.assertEqual(len(h), len(r["samples"]))
        for step in h:
            airborne = 1 < step["time_s"] <= 301
            seats = step["resultants"][1:]
            for seat in seats:
                self.assertAlmostEqual(seat["area_m2"], 90e-6)
                if airborne:
                    self.assertEqual(seat["closed_m2"], 0)
                    self.assertEqual(seat["force_N"], [0]*3)
                else:
                    self.assertGreater(seat["closed_m2"], 0)
            guide = np.array(step["structure"]["foundation_loads_N"])[:16, 2].sum()
            vertical = guide + sum(p["force_N"][2] for p in seats)
            self.assertAlmostEqual(vertical+float(airborne), 2*2700e-6*9.81, places=6)
            self.assertLess(abs(step["imbalance_J"]), 1e-8)

    def test_clearance(self):
        a = posts.lift_off(gap_m=5e-6)["assembly"]
        a["stages"] = a["stages"][:1]
        a["thermal"]["times_s"] = [0,1]
        h = import_contact.solve(**a)["result"]["history"][0]
        self.assertEqual([p["closed_m2"] for p in h["resultants"][1:]], [0, 0])
