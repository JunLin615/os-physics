import json
from pathlib import Path
import unittest

import numpy as np
from os_physics import solve
from os_physics.support_drive import _graded_mass, quadratic_nodes


class QuadraticDrive(unittest.TestCase):
    def setUp(self):
        self.case = json.loads(Path("examples/support_random.json").read_text())
        self.case.update(order=2, audit_modes=2)
        self.case.pop("springs")
        structure = self.case["structure"]
        self.xyz = quadratic_nodes(structure["nodes_m"], structure["tetrahedra"])
        ids = np.flatnonzero(self.xyz[:, 2] == 0)
        dofs = (3*ids[:, None]+np.arange(3)).ravel()
        structure["fixed"] = dofs.tolist()
        for row in self.case["cross_spectrum"]["inputs"]:
            row["pattern"] = (dofs % 3 == 2).astype(float).tolist()

    def test_moments(self):
        mass = _graded_mass()
        x2 = np.array([0, 1, 0, .25, 0, .25])
        self.assertAlmostEqual(x2 @ mass[:, :, 1] @ x2, 1/21)
        np.testing.assert_allclose(mass.sum(axis=(0, 1)), [1/3]*3)

    def test_graded_face_and_balance(self):
        self.case["face_springs"] = [dict(nodes=[2, 0, 1], axis=2, stiffness_N_m3=[1e6, 2e6, 3e6])]
        result = solve(self.case)
        self.assertEqual(len(result["mid_edges"]), 6)
        np.testing.assert_allclose(result["input_W"], result["damping_W"], rtol=1e-10)
        self.case["face_springs"] = [dict(nodes=[0, 1, 2], axis=2, stiffness_N_m3=[2e6, 3e6, 1e6])]
        np.testing.assert_allclose(solve(self.case)["transfer_real"], result["transfer_real"])

    def test_zero_frequency(self):
        self.case.pop("cross_spectrum")
        self.case["observe"] = list(range(10))
        self.case.pop("exposure")
        dofs = np.array(self.case["structure"]["fixed"])
        self.case.update(drive_Hz=[0], prescribed_real_m=[(dofs % 3 == 2).astype(float).tolist()],
                         prescribed_imag_m=[[0]*len(dofs)])
        row = solve(self.case)["samples"][0]
        np.testing.assert_allclose(row["displacement_real_m"], [[0, 0, 1]]*10, atol=1.e-12)

    def test_reject_missing_midpoints(self):
        self.case["face_springs"] = [dict(nodes=[0, 1, 2], axis=2, stiffness_N_m3=[2e6]*3)]
        self.case["structure"]["fixed"].pop()
        with self.assertRaisesRegex(ValueError, "face spring"):
            solve(self.case)

    def test_linear_stress_moments(self):
        from itertools import combinations
        from os_physics._support_random import _Stress
        # Prescribe u_x=x², nu=0. Then sigma_xx=2 E x and <x²>=1/10.
        mesh = dict(self.case["structure"], nodes_m=self.xyz,
                    materials=[dict(E_Pa=1000., nu=0., rho_kg_m3=1.)])
        data = _Stress(mesh, list(combinations(range(4), 2)))
        u = np.zeros((30, 1))
        u[::3, 0] = self.xyz[:, 0]**2
        data.add(u, 1., 2., .1)
        fields = data.result()
        np.testing.assert_allclose(fields["vertex_von_mises_rms_Pa"], [[0, 2000, 0, 0]])
        np.testing.assert_allclose(fields["centroid_von_mises_rms_Pa"], [500])
        np.testing.assert_allclose(fields["von_mises_rms_Pa"], [2000/np.sqrt(10)])
        np.testing.assert_allclose(fields["mean_strain_energy_J"], [200/6])
        np.testing.assert_allclose(fields["damping_W"], [160/6])

    def test_quadratic_energy_balance(self):
        self.case["cross_spectrum"]["element_fields"] = True
        self.case["face_springs"] = [dict(nodes=[0, 1, 2], axis=2, stiffness_N_m3=[2e6, 3e6, 1e6])]
        result = solve(self.case)
        fields = result["element_fields"]
        np.testing.assert_allclose(sum(fields["damping_W"]), result["damping_W"], rtol=1e-10)
        self.assertLess(fields["centroid_von_mises_rms_Pa"][0], fields["von_mises_rms_Pa"][0])
        self.assertLess(fields["von_mises_rms_Pa"][0], max(fields["vertex_von_mises_rms_Pa"][0]))
