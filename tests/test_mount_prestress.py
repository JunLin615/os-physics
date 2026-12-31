import unittest

import numpy as np

from os_physics import examples
from os_physics._mount_modes import _initial_stress
from os_physics.project import run


class Prestress(unittest.TestCase):
    def test_affine_energy(self):
        x = np.array([[1, 1, 0], [1, 2, 0], [1, 0, 4], [3, 1, 1]], float)
        # V=8/6. Only u_y is nonzero with gradient (2,-1,3).
        u = np.zeros_like(x)
        u[:, 1] = 12+x @ [2, -1, 3]
        K = _initial_stress(x, [[0, 1, 2, 3]], [[-2, 3, 1, 4, -5, 6]])
        expected = (8/6)*(-8+3+9-16+30+72)
        self.assertAlmostEqual(u.ravel() @ K @ u.ravel(), expected)
        np.testing.assert_allclose(K @ np.ones(12), 0., atol=1e-14)

    def setUp(self):
        self.job = examples.load("analysis/tie_preload")
        self.job["materials"]["pad"]["rho_kg_m3"] = 2700
        self.job["vibration"] = dict(stage=0, count=48, geometric_stiffness=True)

    def solve(self):
        return run(self.job, "import_contact")["vibration"]

    def test_modal_pulse_and_harmonic(self):
        dt = 1e-6
        loads = self.job["stages"][1]["loads"]
        self.job["vibration"].update(
            transient=dict(times_s=[0, dt], mass_per_s=0, loads=[[], loads]),
            harmonic=dict(drive_Hz=[0], mass_per_s=0, loads=loads))
        result = self.solve()
        self.assertEqual(result["stability"]["status"], "stable")
        omega2 = (2*np.pi*np.asarray(result["frequency_Hz"]))**2
        phi = np.asarray(result["mass_normalized_modes"]).reshape(48, 48)
        first = result["transient"][1]
        f = phi @ np.ravel(first["loads_N"])
        np.testing.assert_allclose(np.ravel(first["relative_m"]),
                                   phi.T @ (f/(omega2+4/dt**2)), atol=1e-18)
        dc = result["harmonic"]["responses"][0]
        np.testing.assert_allclose(np.ravel(dc["relative_real_m"]), phi.T @ (f/omega2), atol=1e-18)
        self.job["vibration"]["geometric_stiffness"] = False
        self.assertLess(omega2[0], (2*np.pi*self.solve()["frequency_Hz"][0])**2)

    def test_weak_support(self):
        self.job["stages"] = self.job["stages"][:1]
        for body in self.job["bodies"].values():
            body["foundations"]["mount"]["stiffness_N_m3"] = 1e7
        result = self.solve()
        self.assertEqual(result["stability"]["status"], "unstable")
        self.assertGreater(result["stability"]["negative_modes"], 0)
        self.assertNotIn("frequency_Hz", result)
        self.job["stages"] = [{}]
        self.assertEqual(self.solve()["stability"]["status"], "blocked")
