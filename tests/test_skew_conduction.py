import unittest
from unittest.mock import patch

import numpy as np

from benchmarks import skew_conduction as skew


class Skew(unittest.TestCase):
    def test_p2_exact_load_recovers_quadratic_when_uniform_across_top(self):
        with patch.object(skew,"B",0.):
            s = skew.model(2)["structure"]
            _, expected, _ = skew.exact(np.array(s["nodes_m"]))
            np.testing.assert_allclose(skew.exact_load_solution(s), expected, atol=1e-16, rtol=0)

    def test_reversal_and_distinct_error_terms(self):
        coarse = skew.compare(1,1)
        fine = skew.compare(2,2)
        self.assertLess(coarse["slope_ppm"],0)
        self.assertLess(abs(coarse["balance_W"]),1e-10)
        self.assertAlmostEqual(fine["exact_ppm"],150)
        self.assertLess(fine["conduction_error_ppm"],-10)
        self.assertLess(fine["interpolation_error_ppm"],-3)
        self.assertGreater(fine["solid_error_ppm"],1)
        self.assertLess(fine["max_node_error_K"],coarse["max_node_error_K"])
        self.assertLess(fine["max_vertex_error_nm"],200)

    def test_rail_force_and_line_of_action(self):
        first = skew.compare(2,1,True)["rail"]
        second = skew.compare(2,2,True)["rail"]
        self.assertAlmostEqual(second["exact_N"],-2450)
        self.assertLess(abs(second["residual_N"]),1e-8)
        self.assertLess(abs(second["force_N"]+2450),20)
        np.testing.assert_allclose(second["center_xz_m"],[.04/7,.02/3],atol=.00011)
        self.assertLess(second["max_component_error_MPa"],2)
        self.assertGreater(first["max_component_error_MPa"],6)
        # At fixed n a better stress field can still have a worse resultant.
        self.assertLess(abs(first["force_N"]+2450),abs(second["force_N"]+2450))

    def test_crystal_affine_potential(self):
        from benchmarks.crystal_rail import model, STRESS
        from os_physics import solve
        with patch.object(skew,"B",0.):
            s = model(2)["structure"]
            x = np.array(s["nodes_m"])
            _, expected, _ = skew.exact(x)
            # Switch off only the nonlinear potential map to isolate elastic rotation.
            del s["materials"][0]["alpha_law"]
            d = skew.A*x[:,2]/skew.L
            r = solve(dict(s,kind="solid",delta_K=d.tolist()))
            np.testing.assert_allclose(r["displacement_m"],expected,atol=1e-16)
            sigma = np.zeros_like(r["stress_Pa"])
            sigma[:,1] = STRESS*d[s["tetrahedra"]].mean(axis=1)
            np.testing.assert_allclose(r["stress_Pa"],sigma,atol=1e-5,rtol=0)
            self.assertLess(r["traction_jumps"]["rms_Pa"],1e-5)
