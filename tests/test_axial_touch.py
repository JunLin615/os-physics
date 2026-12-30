from fractions import Fraction
import json
from pathlib import Path
import unittest

from os_physics import solve
from os_physics.axial_touch import solve as touch


def segment(p, v, **kwargs):
    return touch(penetration_m=p, velocity_m_s=v, duration_s=1, stiffness_N_m=1, **kwargs)


class Touch(unittest.TestCase):
    def test_grazing_error(self):
        data = json.loads((Path(__file__).parents[1]/"examples/axial_touch.json").read_text())
        r = solve(data)
        self.assertEqual(r["nominal"]["roots"][0]["total_multiplicity"], 2)
        self.assertEqual(r["duration_s"], [0., .25])
        self.assertEqual(r["lower_path"]["roots"], [])
        self.assertEqual([a["time_s"][0] for a in r["upper_path"]["roots"]], [.375, .625])
        # Peak force 1/16 N, parabolic area 2/3 of bounding rectangle.
        a, b = r["upper_path"]["impulse_N_s"]
        self.assertLessEqual(a, Fraction(1, 96))
        self.assertGreaterEqual(b, Fraction(1, 96))

    def test_three_and_cluster(self):
        # (4x-1)(2x-1)(4x-3)
        for depth, distinct in ((0, [3]), (4, [1]*3)):
            r = segment([-3, 3], [22, 22], depth=depth)
            roots = r["nominal"]["roots"]
            self.assertEqual([a["distinct"] for a in roots], distinct)
            if depth:
                self.assertEqual([a["after"] for a in roots], [1, -1, 1])
                self.assertEqual(r["duration_s"], [.5, .5])

    def test_repeated_nondyadic(self):
        for p, v, order in (([1, 4], [-6, 12], 2), ([-1, 8], [9, 36], 3)):
            root, = segment(p, v)["nominal"]["roots"]
            self.assertEqual(root["total_multiplicity"], order)
            self.assertLess(root["time_s"][0], Fraction(1, 3))
            self.assertGreater(root["time_s"][1], Fraction(1, 3))
            self.assertEqual(root["before"], (-1)**order)

    def test_endpoints_and_flat(self):
        r = segment([0, 0], [1, -1])
        a, b = r["nominal"]["roots"]
        self.assertEqual([a["before"], a["after"], b["before"], b["after"]], [None, 1, 1, None])
        self.assertEqual(r["duration_s"], [1., 1.])
        self.assertTrue(segment([0, 0], [0, 0])["nominal"]["coincident"])
        self.assertEqual(segment([2, 2], [0, 0])["impulse_N_s"], [2., 2.])

    def test_bad(self):
        for kwargs in (dict(depth=True), dict(error_m=-1), dict(depth=100)):
            with self.assertRaises(ValueError):
                segment([0, 1], [1, 1], **kwargs)
