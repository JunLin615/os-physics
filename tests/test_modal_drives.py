from fractions import Fraction as Q
from itertools import product
import unittest

import numpy as np

from os_physics.modal_reduction import drive_envelope


class DriveEnvelope(unittest.TestCase):
    def test_unit_norm(self):
        boxes = [[(3, 3), (1, 1)], [(-4, -4), (4, 4)]]
        out = drive_envelope(boxes)
        self.assertEqual(out["peak_m2"], (25, 25))
        self.assertEqual(out["gain_ray"], [3, -4])
        self.assertEqual(out["objective"], 0)
        self.assertEqual(drive_envelope(boxes, domain="box")["peak_m2"], (49, 49))

    def test_witness_for_every_corner(self):
        boxes = [[(-4, -3), (-1, 0)], [(-20, 1), (1, 2)], [(Q(1, 2), 1), (0, 1)]]
        for domain in ("ball", "box"):
            out = drive_envelope(boxes, domain=domain)
            ray = out["gain_ray"]
            lower, upper = out["peak_m2"]
            self.assertEqual(out["objective"], 0)
            self.assertEqual(ray[1], 0)
            norm2 = sum(x*x for x in ray) if domain == "ball" else 1
            extrema = []
            for point in product(*(row[0] for row in boxes)):
                value = sum(a*b for a, b in zip(point, ray, strict=True))
                self.assertGreaterEqual(value**2, norm2*lower)
                extrema.append(sum(x*x for x in point) if domain == "ball"
                               else sum(map(abs, point))**2)
            self.assertEqual(max(extrema), upper)

    def test_sign_and_integer_safety(self):
        out = drive_envelope(np.array([[[-2**62, 2**62]]], dtype=np.int64))
        self.assertEqual(out["peak_m2"], (0, 2**124))
        self.assertEqual(out["gain_ray"], [0])

    def test_invalid(self):
        for boxes in ([], [[(2, 1)]], [[(1, 2, 3)]], [(1, 2)]):
            with self.assertRaises(ValueError):
                drive_envelope(boxes)
        with self.assertRaises(ValueError):
            drive_envelope([[(1, 2)]], domain="sphere")
