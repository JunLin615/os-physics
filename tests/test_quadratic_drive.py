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

    def test_reject_missing_midpoints_and_stress(self):
        self.case["face_springs"] = [dict(nodes=[0, 1, 2], axis=2, stiffness_N_m3=[2e6]*3)]
        self.case["cross_spectrum"]["element_fields"] = True
        with self.assertRaisesRegex(ValueError, "element_fields"):
            solve(self.case)
        self.case["cross_spectrum"]["element_fields"] = False
        self.case["structure"]["fixed"].pop()
        with self.assertRaisesRegex(ValueError, "face spring"):
            solve(self.case)
