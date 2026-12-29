import unittest

import numpy as np

from os_physics.frame import solve


E, A, I, rho = 200e9, 1e-4, 1e-8/12, 7800


def beam(n=1, **props):
    return dict(nodes_m=[[i/n, 0] for i in range(n+1)], fixed=[0, 1, 2],
                elements=[dict(nodes=[i, i+1], E_Pa=E, area_m2=A, I_m4=I,
                               rho_kg_m3=rho, **props) for i in range(n)])


class FrameTest(unittest.TestCase):
    def test_tip(self):
        result = solve(**beam(), loads=[[0, 0, 0], [0, -1, 0]])
        np.testing.assert_allclose(result["displacement_m_rad"][1],
                                   [0, -1/(3*E*I), -1/(2*E*I)])
        np.testing.assert_allclose(result["reaction_N_Nm"][0], [0, 1, 1])

    def test_mode_convergence(self):
        hz = 1.875104068711961**2 * np.sqrt(E*I/(rho*A))/(2*np.pi)
        err = [abs(solve(**beam(n), modes=1)["frequency_Hz"][0]/hz - 1)
               for n in (1, 2, 4)]
        self.assertTrue(err[0] > err[1] > err[2])
        self.assertLess(err[2], 4e-5)

    def test_gravity_vertical_member(self):
        case = beam()
        case["nodes_m"][1] = [0, 1]
        result = solve(**case, gravity_m_s2=[10, -10])
        np.testing.assert_allclose(result["displacement_m_rad"][1][:2],
                                   [10*rho*A/(8*E*I), -10*rho/(2*E)])

    def test_thermal(self):
        case = beam(alpha_per_K=1e-5, delta_K=10, gradient_K_m=20)
        result = solve(**case)
        np.testing.assert_allclose(result["displacement_m_rad"][1],
                                   [1e-4, -1e-4, -2e-4])
        self.assertAlmostEqual(result["axial_stress_Pa"][0], 0)
        case["fixed"] = list(range(6))
        result = solve(**case)
        self.assertAlmostEqual(result["axial_stress_Pa"][0], -E*1e-4)

    def test_invalid(self):
        case = beam()
        case["fixed"] = [0, 1]
        with self.assertRaisesRegex(ValueError, "fixed"):
            solve(**case)
        case["elements"][0]["nodes"] = [-1, 0]
        with self.assertRaisesRegex(ValueError, "indices"):
            solve(**case)
