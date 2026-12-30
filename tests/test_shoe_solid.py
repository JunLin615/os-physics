import unittest

import numpy as np

from benchmarks.shoe_solid import case, compare
from os_physics import surface_contact


class SolidShoe(unittest.TestCase):
    def test_series_pressure(self):
        # Uniform axial expansion, zero Poisson ratio, frictionless and insulated.
        for level in (None, 0, 1):
            data = case(1, level, 1, 0.)
            data["patches"][0]["slope_W_KN"] = 0.
            result = surface_contact.solve(**data)
            first = result["history"][0]
            p = (6*2e-5*.02-2e-6)/(1/5e12+.02/70e9)
            np.testing.assert_allclose(first["pressure_Pa"], p, rtol=1e-11)
            np.testing.assert_allclose(first["resultants"][0]["force_N"], [-1e-4*p, 0, 0])
            self.assertEqual(len(first["state"]), 24 if level else 6)

    def test_feedback_and_recontact(self):
        rows = compare(1, 1, 1)["samples"]
        low, high = rows[1]["delta_pressure_Pa"]
        self.assertLess(low, -1e4)
        self.assertGreater(high, 1e4)
        self.assertGreater(rows[1]["delta_peak_abs_K"], .001)
        for r in rows[2:4]:
            self.assertEqual(r["force_N"], [0., 0., 0.])
            self.assertEqual(r["slip_J"]+r["stored_shear_J"], 0.)
        self.assertGreater(rows[4]["closed_m2"], 0)
        self.assertGreater(rows[-1]["cumulative_J"], rows[1]["cumulative_J"])
        self.assertLess(max(abs(r["imbalance_J"]) for r in rows), 1e-11)

    def test_partial_face(self):
        data = case(1, 1, 1, 0.)
        data["structure"]["fixed"] = list(range(24))
        data["steps"][0] = dict(support_m=[[-2.5e-6, 0, 0]], rotation_rad=[[0, 1e-4, 0]])
        # Half face closed, peak pressure 2.5 MPa, linear to zero at mid-depth.
        first = surface_contact.solve(**data)["history"][0]["resultants"][0]
        self.assertAlmostEqual(first["closed_m2"], 5e-5, delta=1e-16)
        self.assertAlmostEqual(first["force_N"][0], -62.5)
        self.assertAlmostEqual(first["normal_error_N"][0], 0.)

    def test_no_ambiguous_rule(self):
        for level in (False, -1, .5):
            with self.assertRaisesRegex(ValueError, "interior_level"):
                surface_contact.solve(**case(1, level, 1))
