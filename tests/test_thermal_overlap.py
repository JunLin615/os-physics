import unittest

import numpy as np

from benchmarks.shoe_partner_moments import moments, slab_grid
from os_physics import mesh, thermal_overlap


class ThermalOverlap(unittest.TestCase):
    def test_kink_independent_ordered_coordinate_rule(self):
        a = slab_grid(3, True, 2)
        b = slab_grid(1, True, 1)
        result = thermal_overlap.operators(a, b)
        mean, cross, gram = moments(3, 2, True)
        volume = .02*.01**2
        np.testing.assert_allclose(result["cell_mean"].toarray(), mean, atol=1e-15)
        np.testing.assert_allclose(result["cross_m3"].toarray()/volume, cross, atol=1e-15)
        np.testing.assert_allclose(result["gram_m3"].toarray()/volume, gram, atol=1e-15)
        T = np.maximum(0., np.array(a["nodes_m"])[:, 0]/.02-5/9)
        r = thermal_overlap.solve(a, b, T, 1e6)
        self.assertGreaterEqual(min(r["rise_K"]), 0.)
        self.assertAlmostEqual(r["source_J"], (4/9)**2, delta=1e-15)
        self.assertAlmostEqual(r["difference_J"], 0., delta=1e-15)

    def test_reciprocity_and_affine_fit(self):
        size = [.02, .01, .01]
        origin = [-.001, .1, -.005]
        a = mesh.solve([2, 1, 1], size, "bench", origin, axis_fractions=dict(x=[0., .2, 1.]))
        b = mesh.solve([1, 2, 1], size, "bench", origin, mirror_axes="y")
        lhs = thermal_overlap.operators(a, b)
        rhs = thermal_overlap.operators(b, a)
        np.testing.assert_allclose(lhs["cross_m3"].toarray(), rhs["cross_m3"].toarray().T, atol=1e-21)
        field = lambda g: np.array(g["nodes_m"]) @ [40., 20., -80.]
        for s, t in ((a, b), (b, a)):
            r = thermal_overlap.solve(s, t, field(s), 1e6, fit=True)
            np.testing.assert_allclose(r["rise_K"], field(t), atol=1e-13, rtol=0.)
            np.testing.assert_allclose(r["cell_mean_K"], field(t)[t["tetrahedra"]].mean(axis=1),
                                       atol=1e-13, rtol=0.)
            for key in ("source_coverage_error", "target_coverage_error", "difference_J"):
                self.assertLess(abs(r[key]), 1e-13)

    def test_invalid_chart(self):
        a = mesh.solve([1]*3, [1.]*3, "plate")
        for b in (dict(a, frame="other"), dict(a, nodes_m=a["nodes_m"][::-1]),
                  dict(a, tetrahedra=a["tetrahedra"][::-1]), mesh.solve([1]*3, [2.]*3, "plate")):
            with self.assertRaises(ValueError):
                thermal_overlap.operators(a, b)
        for x, capacity in (([0.]*7, 1.), ([np.nan]*8, 1.), ([0.]*8, -1.)):
            with self.assertRaises(ValueError):
                thermal_overlap.solve(a, a, x, capacity)

    def test_variance_kink_and_large_offset(self):
        a = mesh.solve([2, 1, 1], [1.]*3, "bench", axis_fractions=dict(x=[0., .25, 1.]))
        b = mesh.solve([1, 1, 1], [1.]*3, "bench")
        t = np.maximum(np.array(a["nodes_m"])[:, 0]-.25, 0.)
        r = thermal_overlap.solve(a, b, t, 1.)
        actual = r["cell_variance_K2"]
        square = np.mean(np.square(r["cell_mean_K"])+actual)
        self.assertAlmostEqual(square, .75**3/3, delta=1e-15)
        shifted = thermal_overlap.solve(a, b, t+2.**30, 1., fit=True)
        np.testing.assert_allclose(shifted["cell_variance_K2"], actual, atol=1e-15, rtol=0.)
        self.assertEqual(thermal_overlap.solve(a, b, np.ones(len(t)), 1.)["cell_variance_K2"], [0.]*6)

    def test_compact_case(self):
        import json
        from pathlib import Path
        from os_physics import solve
        case = json.loads((Path(__file__).resolve().parents[1]/"examples"/"thermal_overlap.json").read_text())
        r = solve(case)
        self.assertAlmostEqual(r["source_J"], .64)
        self.assertAlmostEqual(r["target_J"], .64)
        self.assertEqual(len(r["cell_variance_K2"]), 12)
        full = solve(dict(case, source=mesh.solve(**case["source"]), target=mesh.solve(**case["target"])))
        self.assertEqual(full, r)
        for extra in (dict(nodes_m=[]), dict(tetrahedra=[]), dict(misspelled=1)):
            with self.assertRaises(ValueError):
                solve(dict(case, source=dict(case["source"], **extra)))

    def test_barycentric_temperature_covariance(self):
        a = mesh.solve([2, 1, 1], [1.]*3, "bench", axis_fractions=dict(x=[0., .25, 1.]))
        b = mesh.solve([1, 2, 1], [1.]*3, "bench", mirror_axes="y")
        linear = np.array(a["nodes_m"]) @ [3., 5., -4.]
        cov = thermal_overlap.operators(a, b)["cell_covariance"]
        vertices = np.array(b["nodes_m"])[b["tetrahedra"]] @ [3., 5., -4.]
        expected = (vertices-vertices.mean(axis=1, keepdims=True))/20
        np.testing.assert_allclose((cov @ linear).reshape(-1, 4), expected, atol=1e-15)
        r = thermal_overlap.solve(a, b, linear+2.**30, 1.)
        np.testing.assert_allclose(r["cell_covariance_K"], expected, atol=1e-15)
        np.testing.assert_allclose(20*(expected**2).sum(axis=1), r["cell_variance_K2"], atol=1e-14)

    def test_first_moment_of_kink(self):
        a = mesh.solve([2, 1, 1], [1.]*3, "bench", axis_fractions=dict(x=[0., .25, 1.]))
        b = mesh.solve([1, 1, 1], [1.]*3, "bench")
        t = np.maximum(np.array(a["nodes_m"])[:, 0]-.25, 0.)
        r = thermal_overlap.solve(a, b, t, 1.)
        x = np.array(b["nodes_m"])[b["tetrahedra"], 0]
        cov = np.asarray(r["cell_covariance_K"])
        mixed = np.mean((cov*x).sum(axis=1)+x.mean(axis=1)*r["cell_mean_K"])
        self.assertAlmostEqual(mixed, .75**3/3+.25*.75**2/2, delta=1e-15)
        self.assertTrue(np.all(20*(cov**2).sum(axis=1) < r["cell_variance_K2"]))
