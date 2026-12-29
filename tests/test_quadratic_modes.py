import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve
from os_physics.solid_modes import _quadratic_mass


class QuadraticModes(unittest.TestCase):
    def setUp(self):
        self.case = json.loads(Path("examples/solid_modes.json").read_text())
        self.case.update(order=2, modes=12, base_m_s2=[1., 2., 3.])

    def test_mass_integrals(self):
        m = _quadratic_mass()[::3, ::3]
        self.assertGreater(np.linalg.eigvalsh(m).min(), 0)
        np.testing.assert_allclose(m.sum(axis=1), [-.05]*4+[.2]*6)
        x = np.array([0, 1, 0, 0, .5, 0, 0, .5, .5, 0])
        # Mean x^4 in the unit simplex: integrate 3 x^4 (1-x)^2.
        self.assertAlmostEqual(x**2 @ m @ (x**2), 1/35)

    def test_static_limit_and_orthogonality(self):
        for foundation in ([], [dict(faces=[[1, 2, 3]], tangent_N_m3=1.e5, normal_N_m3=2.e5)]):
            case = dict(self.case, foundations=foundation)
            data = solve(case)
            for key in ("drive_Hz", "modes", "base_m_s2", "damping_ratio"):
                del case[key]
            static = solve(dict(case, kind="solid", gravity_m_s2=[-1., -2., -3.]))
            self.assertEqual(data["mid_edges"], static["mid_edges"])
            ref = static["displacement_m"] + static["mid_displacement_m"]
            np.testing.assert_allclose(data["relative_real_m"][0], ref, atol=1e-15)
            phi = np.asarray(data["mode_shapes"]).reshape(12, 30)
            np.testing.assert_allclose(phi @ (200*_quadratic_mass()) @ phi.T, np.eye(12), atol=1e-12)

    def test_sparse_equivalence(self):
        low = solve(dict(self.case, modes=3))
        full = solve(self.case)
        np.testing.assert_allclose(low["frequency_Hz"], full["frequency_Hz"][:3])
        self.assertLess(max(low["relative_residual"]), 1e-10)

    def test_validation(self):
        for updates in [dict(order=True), dict(fixed=[]), dict(modes=13),
                        dict(materials=[dict(E_Pa=1.e6, nu=.3)])]:
            with self.assertRaises(ValueError):
                solve(dict(self.case, **updates))
