import json
from pathlib import Path
from unittest import TestCase

import numpy as np

from os_physics import solve


class PrincipalExpansion(TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/principal.json").read_text())
        self.mat = self.case["materials"]["A"]

    def test_rotated_mirror(self):
        # Uniform heating, principal strains 210, 40, -10 microstrain.
        # The pins choose the upper triangular displacement gradient.
        for sign in (-1, 1):
            self.mat["principal_expansion"]["axes"] = [
                [.8, sign*.6, 0], [-sign*.6, .8, 0], [0, 0, 1]]
            for order in (1, 2):
                r = solve(dict(self.case, order=order))
                fields = r["fields"]["structure"]
                points = np.array(r["case"]["structure"]["nodes_m"])
                displacement = np.array(fields["displacement_m"])
                if order == 2:
                    points = np.vstack([points, points[fields["mid_edges"]].mean(axis=1)])
                    displacement = np.vstack([displacement, fields["mid_displacement_m"]])
                x, y, z = points.T
                expected = 1e-6*np.column_stack([148.8*x + sign*163.2*y, 101.2*y, -10*z])
                np.testing.assert_allclose(displacement, expected, atol=1e-16, rtol=0)
                np.testing.assert_allclose(fields["stress_Pa"], 0., atol=1e-5)
                m = r["anchors"]["end"]["mirror"]
                np.testing.assert_allclose(m["path_gradient"], [0, -sign*326.4e-6, 0], atol=1e-15)
                self.assertLess(m["residual_rms_m"], 1e-16)

    def test_constrained_uniaxial_expansion(self):
        # Thermal strain is 1e-4 n n^T. All three shear pairs are active.
        n = np.array([1., 2., 2.])/3
        axes = [n.tolist(), [2/3, 1/3, -2/3], [-2/3, 2/3, -1/3]]
        mat = dict(E_Pa=1e9, nu=.25,
                   principal_expansion=dict(axes=axes, alpha_per_K=[1e-5, 0, 0]))
        r = solve(dict(kind="solid", frame="bench", nodes_m=[[0,0,0], [1,0,0], [0,1,0], [0,0,1]],
                       materials=[mat], material_ids=[0], tetrahedra=[[0,1,2,3]],
                       fixed=list(range(12)), delta_K=[10]*4))
        stress = -4e4*np.eye(3) - 8e4*np.outer(n,n)
        np.testing.assert_allclose(r["stress_Pa"][0], stress[[0,1,2,0,1,2],[0,1,2,1,2,0]])

    def test_invalid(self):
        spec = self.mat["principal_expansion"]
        for axes in (np.diag([1,1,-1]), np.ones((3,3)), np.eye(2)):
            spec["axes"] = axes.tolist()
            with self.assertRaisesRegex(ValueError, "axes"):
                solve(self.case)
        spec["axes"] = np.eye(3).tolist()
        self.mat["alpha_law"]["slope_per_K2"] = 1e-6
        with self.assertRaisesRegex(ValueError, "coefficients"):
            solve(self.case)
        self.mat["alpha_per_K"] = 0.
        with self.assertRaisesRegex(ValueError, "principal_expansion"):
            solve(self.case)
