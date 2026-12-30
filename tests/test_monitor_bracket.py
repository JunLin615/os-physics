import unittest
from benchmarks.monitor_bracket import reading, study


class Bracket(unittest.TestCase):
    def test_affine_and_angle(self):
        for bias in (-3e-6, 0.0, 5e-6):
            for speed in (-2e-6, 0.0, 1e-6):
                x, y, z = (bias + speed * t for t in (0.05, 0.35, 0.65))
                for angle in (-1e-5, 0.0, 2e-5):
                    self.assertAlmostEqual(
                        reading(x, y - 0.1 * angle, z, 0.1), angle, delta=1e-18
                    )

    def test_curvature_is_sharp(self):
        # Average of a*t^2/2 on [t,t+w] with a = 2 µm/s².
        vals = [1e-6 * (t * t + t * 0.1 + 0.01 / 3) for t in (0.0, 0.3, 0.6)]
        self.assertAlmostEqual(reading(*vals, 0.1), 0.9e-6, delta=1e-18)

    def test_installed_composition(self):
        out = study()
        self.assertAlmostEqual(out["two_window_rad"], -4.93288146e-6, delta=1e-14)
        self.assertAlmostEqual(
            out["three_window_rad"], out["analytic_rad"], delta=1e-16
        )
        self.assertLess(out["fixed_first_total_rad"], 1e-6)
        self.assertAlmostEqual(out["latest_available_s"], 0.701)
