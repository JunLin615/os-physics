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


class DriveSelection(unittest.TestCase):
    def test_integer_design(self):
        from itertools import combinations
        from os_physics.modal_reduction import drive_bands

        terms = np.random.default_rng(178).integers(-7, 10, (5, 3, 9))
        for domain in ("ball", "box"):
            for exchanges in (None, 0, 1, 2):
                scores = []
                for omit in combinations(range(1, 9), 4):
                    if exchanges is not None and sum(j < 5 for j in omit) != exchanges:
                        continue
                    rows = terms[:, :, omit].sum(axis=2)
                    values = [(sum(row*row) if domain == "ball" else sum(abs(row))**2)
                              for row in rows]
                    scores.append((max(values), omit))
                scores.sort()
                trial = drive_bands(terms, keep=5, prefix=1, width=1,
                                    quantum=1, domain=domain, exchanges=exchanges)
                self.assertEqual(trial["combinations"], len(scores))
                self.assertEqual(trial["rounded_peak_squared"], scores[0][0])
                self.assertEqual(trial["second_peak_squared"],
                                 scores[1][0] if len(scores) > 1 else None)
                omitted = tuple(i for i in range(9)
                                if sum(i >= b for b in trial["boundaries"]) % 2)
                self.assertEqual(omitted, scores[0][1])

    def test_joint_rounding_bound(self):
        from os_physics.modal_reduction import drive_bands

        # Both two-mode bands round to zero on each drive.
        terms = [[[0, Q(1, 4), Q(1, 4), 0, Q(1, 2)]]*3]
        for domain, error in (("box", 9), ("ball", 3)):
            trial = drive_bands(terms, keep=1, prefix=1, width=2,
                                quantum=1, domain=domain)
            self.assertEqual(trial["rounded_peak_squared"], 0)
            self.assertEqual(trial["allowance_squared"], error)

    def test_overflow_and_domain(self):
        from os_physics.modal_reduction import drive_bands

        opts = dict(keep=1, prefix=1, width=1, quantum=1)
        for domain, size in (("box", 2**62), ("ball", 2**31)):
            with self.assertRaises(ValueError):
                drive_bands([[[0, size], [0, -size]]], domain=domain, **opts)
        with self.assertRaises(ValueError):
            drive_bands([[[0, 1]]], domain="cone", **opts)
        with self.assertRaises(ValueError):
            drive_bands([[0, 1]], **opts)
