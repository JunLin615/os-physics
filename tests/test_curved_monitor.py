import unittest

import numpy as np

from os_physics import examples, solve


class CurvedMonitor(unittest.TestCase):
    def setUp(self):
        self.case = examples.load("curved_monitor")
        self.fields = self.case["snapshots"][0]["structure"]

    def test_midplane(self):
        row = solve(self.case)["samples"][0]
        np.testing.assert_allclose(row["reading_rad"], [-np.arctan(.001), 0], atol=1e-15)
        self.assertAlmostEqual(row["far"]["distance_m"], .2002)
        self.assertLess(row["far"]["residual_m"], 1e-15)

    def test_spot_across_curvature(self):
        spot = self.case["spot"] = examples.load("spot_monitor")["spot"]
        spot["offsets_m"] = [[0,-.005],[0,0],[0,.005]]
        row = solve(self.case)["samples"][0]
        # Profile 1-(z/.01)^2 gives weighted mean .875.
        np.testing.assert_allclose(row["reading_rad"], [-np.arctan(.000875), 0], atol=1e-15)
        for r, v in zip(row["far"]["rays"], [.75, 1, .75]):
            self.assertAlmostEqual(r["distance_m"], .2+.0002*v)

    def test_enters_beyond_chord(self):
        # Ray falls just outside the undeformed right edge. Add a central reference ray.
        spot = self.case["spot"] = examples.load("spot_monitor")["spot"]
        spot.update(offsets_m=[[0,0],[.00505,0]], power_W=[.004,.001])
        result = solve(self.case)
        self.assertTrue(result["reference"]["far"]["partial"])
        row = result["samples"][0]
        self.assertEqual(row["far"]["captured_W"], .005)
        self.assertEqual(row["near"]["captured_W"], .004)
        self.assertAlmostEqual(row["far"]["rays"][1]["uv_m"][0], .00495)

    def test_coupled_coordinate(self):
        # Make the deflection depend on the unknown material coordinate.
        self.fields["mid_displacement_m"][-1] = [0,0,0]
        far = solve(self.case)["samples"][0]["far"]
        # At t=1/2, y=0.02*s-.005 and correction=.0002*s.
        self.assertAlmostEqual(far["weights"][1], .005/.0202)
        self.assertLess(far["residual_m"], 1e-15)

    def test_limits(self):
        self.fields["mid_displacement_m"][-1] = [0,.02,0]
        with self.assertRaisesRegex(ValueError, "unique hit"):
            solve(self.case)
        self.fields["mid_edges"].pop()
        self.fields["mid_displacement_m"].pop()
        with self.assertRaisesRegex(ValueError, "missing triangle edge"):
            solve(self.case)
