from copy import deepcopy
import json
import math
import unittest

from benchmarks.fin_clock_cover import audit_cover
from benchmarks.fin_clock_enclosure import _search, exclude


def sample(c, r, row):
    value = 2. if r[2] <= .125 else 1.
    row.update(lower_uK=value, upper_uK=value)


class ClockTraversal(unittest.TestCase):
    def test_orders_and_partial_covers(self):
        for order in ("depth", "breadth"):
            for budget in range(9):
                result = json.loads(json.dumps(_search(sample, 1., budget, order)))
                checked = audit_cover(result)
                self.assertEqual(checked["all_excluded"], budget >= 7)
                self.assertEqual(checked["pending"], result["pending"])
                bounds = checked["pending_delay_s_ppm_shift_s"]
                if budget >= 7:
                    self.assertEqual(bounds, [])
                    self.assertEqual(result["excluded"], 4)
                if budget == 0:
                    self.assertLessEqual(bounds[0][0], .1)
                    self.assertGreaterEqual(bounds[0][1], .14)
                    self.assertEqual(bounds[1:], [[0., 40.], [-.5, .5]])
            self.assertEqual([a["centre"][2] for a in result["audits"][:3]],
                             [0., .25, .375] if order == "depth" else [0., -.25, .25])
        with self.assertRaises(ValueError):
            exclude(order="unknown")

    def test_holes_and_altered_reports(self):
        for order in ("depth", "breadth"):
            data = _search(sample, 1., 2, order)
            for i in range(3):
                bad = deepcopy(data)
                r = bad["remaining"][i][1]
                r[2] = math.nextafter(r[2], 0.)
                with self.assertRaisesRegex(ValueError, "gap"):
                    audit_cover(bad)
            bad = deepcopy(data)
            bad["remaining"].pop()
            with self.assertRaisesRegex(ValueError, "summary"):
                audit_cover(bad)
            data["audits"][1]["upper_uK"] = .9
            with self.assertRaisesRegex(ValueError, "bracket"):
                audit_cover(data)

    def test_legacy_depth_and_nominal_domain(self):
        data = _search(sample, 1., 3, "depth")
        del data["order"]
        self.assertTrue(audit_cover(data)["covered"])
        # The former binary root misses the upper endpoint.
        data["audits"][0]["centre"][0] = .12
        data["audits"][0]["half_width"][0] = .02
        with self.assertRaisesRegex(ValueError, "gap"):
            audit_cover(data)
