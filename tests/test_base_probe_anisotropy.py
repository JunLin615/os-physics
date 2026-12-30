import unittest

import numpy as np

from benchmarks.base_probe_anisotropy import directional, study
from benchmarks.base_probe_ritz import study as modal


class Anisotropy(unittest.TestCase):
    def test_rotated_extension_energy(self):
        # u_y = (1+P1(x))*(y+2*z), n.eps.n = (1+P1(x))*c*(c+2*s).
        u = np.zeros((3, 4, 3, 3))
        u[1, 0, 0, 0] = .15
        u[1, 0, 1, 0] = .05
        u[1, 0, 0, 1] = .10
        for angle in (-45., 0., 30., 90.):
            theta = np.deg2rad(angle)
            c, s = np.cos(theta), np.sin(theta)
            actual = u.ravel() @ directional(2, angle) @ u.ravel()
            self.assertAlmostEqual(actual, .002*(4/3)*(c*(c+2*s))**2)

    def test_isotropic_rejection_and_resolved_split(self):
        initial = study(2, modulus_Pa=0.)
        self.assertIn("unresolved", initial)
        np.testing.assert_allclose(initial["full_m"], modal(2)["predicted_m"], atol=1e-15, rtol=0.)
        a, b = [study(2, angle_deg=d) for d in (0., 90.)]
        np.testing.assert_allclose(a["frequencies_Hz"], b["frequencies_Hz"], rtol=1e-10)
        self.assertGreater(abs(a["reduced_minus_full_m"][1]-b["reduced_minus_full_m"][1]), 1e-8)
