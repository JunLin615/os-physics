import json
from pathlib import Path
import unittest
import numpy as np

from os_physics import solve


class SolidModes(unittest.TestCase):
    def setUp(self):
        path = Path(__file__).resolve().parents[1] / "examples/solid_modes.json"
        self.case = json.loads(path.read_text())

    def test_fixed_face(self):
        # At the apex each free DOF has mass m/10. Stiffnesses are
        # V times G, G and lambda+2G for a unit height tetrahedron.
        r = solve(self.case)
        self.assertAlmostEqual(r["mass_kg"], 200)
        np.testing.assert_allclose(np.square(2*np.pi*np.array(r["frequency_Hz"])),
                                   [4000, 4000, 12000])
        tip = np.array(r["mode_shapes"])[:, 3, :]
        np.testing.assert_allclose(20*tip.T @ tip, np.eye(3), atol=1e-12)
        np.testing.assert_allclose(np.sum(r["effective_mass_kg"], axis=0), [125]*3)
        self.assertLess(max(r["relative_residual"]), 1e-12)
        w = 20*np.pi
        expected = -2.5/(12000 - w*w + .04j*w*np.sqrt(12000))
        u = complex(r["relative_real_m"][1][3][2], r["relative_imag_m"][1][3][2])
        self.assertAlmostEqual(u, expected)
        self.assertAlmostEqual(r["absolute_accel_real_m_s2"][1][3][2],
                               1 - w*w*expected.real)

    def test_multicell_static_limit(self):
        case = dict(self.case, nodes_m=self.case["nodes_m"] + [[.2, .3, .1]],
                    tetrahedra=[[0, 1, 2, 4], [0, 1, 3, 4], [1, 2, 3, 4], [0, 2, 3, 4]],
                    material_ids=[0]*4, modes=6, base_m_s2=[1, 2, 3])
        r = solve(case)
        for key in ("drive_Hz", "modes", "base_m_s2", "damping_ratio"):
            case.pop(key)
        static = solve(dict(case, kind="solid", gravity_m_s2=[-1, -2, -3]))
        np.testing.assert_allclose(r["relative_real_m"][0], static["displacement_m"],
                                   rtol=1e-10, atol=1e-15)

    def test_diagnostics(self):
        for args in (dict(fixed=[]), dict(modes=4), dict(base_m_s2=None),
                     dict(materials=[dict(E_Pa=1e9, nu=.3)]),
                     dict(drive_Hz=[np.sqrt(4000)/(2*np.pi)], damping_ratio=0)):
            with self.assertRaises(ValueError):
                solve(dict(self.case, **args))

    def test_longitudinal_rod(self):
        # ν=0, transverse motion blocked. First fixed-free wave has L=λ/4.
        errors = []
        for n in (2, 4, 8, 16):
            x = [[i/n, j*.1, k*.1] for i in range(n+1)
                 for j in range(2) for k in range(2)]
            tets = [[4*i+j for j in (0, a, b, 7)] for i in range(n)
                    for a, b in [(1, 3), (3, 2), (2, 6), (6, 4), (4, 5), (5, 1)]]
            fixed = [i for i in range(len(x)*3) if i < 12 or i % 3]
            r = solve(dict(kind="solid_modes", frame="bench", nodes_m=x, tetrahedra=tets,
                           fixed=fixed, materials=[dict(E_Pa=1e6, nu=0, rho_kg_m3=1000)],
                           material_ids=[0]*len(tets)))
            errors.append(abs(r["frequency_Hz"][0]/(np.sqrt(1000)/4)-1))
        self.assertTrue(np.all(np.diff(errors) < 0))
        self.assertLess(errors[-1], 4e-4)
