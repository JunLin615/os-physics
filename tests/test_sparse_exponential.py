import unittest
from unittest.mock import patch

import numpy as np
from os_physics import solve


class SparseSteps(unittest.TestCase):
    def test_pulses_with_sink_and_isolated_mode(self):
        case = dict(kind="thermal", power_W=[0, 0, 1, 0],
                    links=[[0, 1, 3], [1, 2, 1]], fixed_K={"0": 295},
                    convection=[[2, 0.1, 290]], initial_K=[295, 300, 300, 301],
                    times_s=[0, .01, 2, 3], capacity_J_K=[0, 1, .2, 2],
                    extra_power_W=[[2, 0, 0, 0], [0, 3, 0, 2], [0, 0, 0, 0]])
        reference = solve(dict(case, integrator="exponential"))
        result = solve(dict(case, integrator="sparse_exponential"))
        for key in ("history_K", "link_W", "sink_W", "environment_W"):
            np.testing.assert_allclose(result[key], reference[key], atol=1e-11, rtol=0)
        for step, ref in zip(result["intervals"], reference["intervals"]):
            for key in step:
                self.assertAlmostEqual(step[key], ref[key], places=10)
        self.assertAlmostEqual(result["temperature_K"][-1], 302.99)
        self.assertEqual(result["factorizations"], 0)

    def test_insulated_cube(self):
        n = 16
        mode = np.cos(np.pi * (np.arange(n) + .5) / n)
        field = np.einsum("i,j,k->ijk", mode, mode, mode).ravel()
        grid = dict(shape=[n]*3, spacing_m=[1/n]*3, k_W_mK=1, capacity_J_m3K=1)
        with patch("scipy.sparse.csr_matrix.toarray", side_effect=AssertionError):
            result = solve(dict(kind="thermal", grid=grid, integrator="sparse_exponential",
                                initial_K=(300 + field).tolist(), times_s=[0, .01]))
        rate = 12*n*n*np.sin(np.pi/(2*n))**2
        np.testing.assert_allclose(result["temperature_K"], 300 + np.exp(-.01*rate)*field,
                                   atol=2e-12, rtol=0)
        self.assertLess(result["residual_W"], 1e-12)

    def test_equilibrium_and_nonlinear_guard(self):
        case = dict(kind="thermal", integrator="sparse_exponential", power_W=[0],
                    initial_K=[300], times_s=[0, 1], capacity_J_K=[1])
        self.assertEqual(solve(case)["temperature_K"], [300])
        with self.assertRaisesRegex(ValueError, "radiation"):
            solve(dict(case, radiation=[[0, .9, 1, 300]]))
