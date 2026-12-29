from unittest import TestCase
from os_physics import solve


class Laminate(TestCase):
    def test_equal_modulus_bilayer(self):
        a = dict(thickness_m=.001, E_Pa=7e10, nu=.25)
        b = dict(a, intrinsic_Pa=1e8)
        def run(layers):
            return solve(dict(kind="film", layers=layers, radius_m=.01))
        r = run([a,b])
        self.assertAlmostEqual(r["curvature_per_m"], .75 * 1e8 * .75 / 7e10 / .001)
        self.assertAlmostEqual(r["force_N_per_m"], 0)
        self.assertAlmostEqual(r["moment_N"], 0)
        self.assertAlmostEqual(run([b,a])["sag_m"], -r["sag_m"])
        self.assertAlmostEqual(run([b,a,b])["sag_m"], 0)
