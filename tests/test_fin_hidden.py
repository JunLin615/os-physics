import unittest

from benchmarks.fin_hidden import case, readings, study


class HiddenPulse(unittest.TestCase):
    def test_endpoint_witness_and_exposure(self):
        out = study()
        self.assertGreater(out["early_minus_late_K"][0], .12)
        for index, match in zip((1, 3), out["matches"], strict=True):
            lo, hi = match["height_K"]
            self.assertTrue(0 < lo < match["nominal_height_K"] < hi < 1.)
            model = case(index, match["nominal_height_K"])
            self.assertEqual(model["boundary_K"][::4], [300., 300.])
            actual = readings(model)
            self.assertAlmostEqual(sum(actual["end_K"])/2, out["target_rise_K"], places=11)
            self.assertTrue(match["mean_K"][0] < sum(actual["mean_K"])/2 < match["mean_K"][1])

    def test_unresolved(self):
        out = study(position_m=.0078)
        self.assertIn("unresolved", out)
        self.assertNotIn("matches", out)
        with self.assertRaises(ValueError):
            case(2)

    def test_quadrature(self):
        from benchmarks.fin_hidden import quadrature
        for d in (.0005, .0078):
            for i in (1, 3):
                interval = readings(case(i, position_m=d))
                ref = quadrature(i, d)
                for key in ("end_K", "mean_K"):
                    a, b = interval[key]
                    self.assertGreater(ref[key], 0.)
                    self.assertTrue(a < ref[key] < b)
