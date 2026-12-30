import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import mesh, solve


class StressExtrema(unittest.TestCase):
    def setUp(self):
        path = Path(__file__).resolve().parents[1]/"examples/thermal_solid.json"
        self.data = json.loads(path.read_text())

    def test_compression_hidden_from_mechanical_nodes(self):
        self.data["mechanics"].pop("thermal_region_weights")
        for order in (1, 2):
            self.data["mechanics"]["order"] = order
            result = solve(self.data)["mechanics"]
            detail = result["stress_extrema"]
            self.assertLess(detail["mean_difference_Pa"], 1e-6)
            for cell in detail["cells"]:
                self.assertAlmostEqual(cell["principal_min"]["value_Pa"], -22.4e6)
                self.assertAlmostEqual(cell["principal_min"]["point_m"][0], .01)
                self.assertAlmostEqual(cell["principal_max"]["value_Pa"], -8.4e6)
                self.assertLess(cell["von_mises_max"]["value_Pa"], 1e-6)
        self.data.pop("mechanics")
        with self.assertRaises(ValueError):
            solve(self.data)

    def test_quadratic_axial_displacement(self):
        # Exact strain 1e-4 x/L. A body load balances the axial
        # stress gradient and the positive end carries 7 MPa.
        target = mesh.solve(**self.data["target"])
        options = dict(order=2, material_ids=[0]*6,
                       fixed=[3*i+j for i in target["node_sets"]["x-"] for j in range(3)],
                       materials=[dict(E_Pa=7e10, nu=0., rho_kg_m3=1000.)],
                       gravity_m_s2=[-350000., 0., 0.],
                       tractions=[[face, [7e6, 0., 0.]] for face in target["faces"]["x+"]])
        detail = solve(dict(self.data, mechanics=options))["mechanics"]["stress_extrema"]
        self.assertLess(detail["mean_difference_Pa"], 1e-6)
        for r in detail["cells"]:
            np.testing.assert_allclose(r["min_Pa"], np.zeros(6), atol=1e-6)
            np.testing.assert_allclose(r["max_Pa"], [7e6, 0., 0., 0., 0., 0.], atol=1e-6)
            self.assertAlmostEqual(r["von_mises_max"]["value_Pa"], 7e6, delta=1e-6)
            self.assertAlmostEqual(r["principal_max"]["point_m"][0], .02)

    def test_shear_invariants(self):
        from os_physics._thermal_extrema import _invariants

        s = np.array([[2., 2., 2., 0., -3., 0.]])
        lo, hi, vm = _invariants(s)
        self.assertAlmostEqual(lo[0], -1.)
        self.assertAlmostEqual(hi[0], 5.)
        self.assertAlmostEqual(vm[0], 3*np.sqrt(3))

    def test_volume_and_centroid(self):
        # Only the triangular tip from 14 to 16 K contributes.
        # Each of its two sides occupies one fifth of a thermal layer.
        self.data.pop("stress_extrema")
        limits = self.data["stress_limits"]
        limits["none"] = dict(components=[1., 0., 0., 0., 0., 0.], above_Pa=0.)
        limits["all"] = dict(components=[-1., 0., 0., 0., 0., 0.], above_Pa=0.)
        r = solve(self.data)["mechanics"]["stress_extrema"]
        self.assertAlmostEqual(r["covered_m3"], 2e-6, delta=1e-19)
        p = r["above"]["compression"]
        self.assertAlmostEqual(p["fraction"], 1/15)
        self.assertAlmostEqual(p["mean_excess_Pa"], 1.4e6)
        np.testing.assert_allclose(p["centroid_m"], [.01, .005, .005], atol=1e-15)
        self.assertIsNone(r["above"]["none"]["centroid_m"])
        self.assertIsNone(r["above"]["none"]["mean_excess_Pa"])
        self.assertAlmostEqual(r["above"]["all"]["fraction"], 1.)

    def test_equality_and_two_positive_corners(self):
        from os_physics._thermal_extrema import _above

        x = np.array([[[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]]])
        np.testing.assert_array_equal(_above(x, np.zeros((1, 4)), [1.]), np.zeros(5))
        # Uniform tetrahedron gives Beta(2,2) for lambda_0+lambda_1.
        # Integral of (2u-1)+ against 6u(1-u) = 3/16.
        a = _above(x, np.array([[1., 1., -1., -1.]]), [1.])
        self.assertAlmostEqual(a[0], .5)
        self.assertAlmostEqual(a[4], 3/16)

    def test_invalid_limits(self):
        for row in ([0.]*6, [1., 0., 0.], [True]*6):
            with self.assertRaises(ValueError):
                solve(dict(self.data, stress_limits=dict(a=dict(components=row, above_Pa=0.))))

    def test_hydrostatic_ties(self):
        result = solve(dict(self.data, peak_band_Pa=1e-6))
        for cell in result["mechanics"]["stress_extrema"]["cells"]:
            vm = cell["von_mises_max"]["near_peak"]
            np.testing.assert_allclose(vm["point_outer_m"][0], [0., .02], atol=1e-14)
            np.testing.assert_allclose(vm["stress_outer_Pa"][0], [-22.4e6, -8.4e6], atol=1e-6)
            compression = cell["principal_min"]["near_peak"]
            np.testing.assert_allclose(compression["point_outer_m"][0], [.01, .01],
                                       rtol=0, atol=1e-14)
        for bad in (-1, np.nan, True):
            with self.assertRaises(ValueError):
                solve(dict(self.data, peak_band_Pa=bad))

    def test_cut_edges_and_zero_volume(self):
        from os_physics._thermal_extrema import _near_peak
        x = np.vstack((np.zeros(3), np.eye(3)))
        s = np.zeros((4, 6))
        s[:, 0] = [0., 2., 0., 0.]
        for gap in (0., .5, 2.):
            result = _near_peak(x, s, s[:, 0], gap)
            self.assertEqual(result["point_outer_m"], [[1-gap/2, 1], [0, gap/2], [0, gap/2]])
            self.assertEqual(result["stress_outer_Pa"][0], [2-gap, 2])

    def test_exact_tie_preserves_tensor_witness(self):
        cells = solve(self.data)["mechanics"]["stress_extrema"]["cells"]
        for cell in cells:
            peak = cell["von_mises_max"]
            self.assertEqual(peak["value_Pa"], 0.)
            self.assertEqual(peak["method"], "strain_differences")
            self.assertEqual(peak["tensor_peak"]["value_Pa"], peak["max_method_difference_Pa"])
            ties = peak["tied_vertices"]
            np.testing.assert_allclose(ties["point_outer_m"][0], [0., .02], atol=1e-16)
            np.testing.assert_allclose(ties["stress_outer_Pa"][0], [-22400000, -8400000],
                                       atol=1e-6, rtol=0)
            # Independent piecewise-linear temperature at the original witness.
            w = peak["tensor_peak"]
            T = np.interp(w["point_m"][0], np.linspace(0., .02, 7), self.data["rise_K"][:7])
            np.testing.assert_allclose(w["stress_Pa"][:3], -1400000*T, atol=1e-6, rtol=0)

    def test_sub_ulp_deviator_and_engineering_shear(self):
        from os_physics._thermal_extrema import _isotropic_vm
        strain = np.zeros((4, 6))
        strain[0, 0] = 1e-21
        strain[1, 4] = -1e-21
        alpha = np.array([1., 1., 1., 0., 0., 0.])*1e-5
        vm = _isotropic_vm(np.eye(4), strain, np.full(4, 16.), alpha, 28e9)
        np.testing.assert_allclose(vm, [56e-12, np.sqrt(3)*28e-12, 0., 0.], rtol=1e-14)
        alpha[2] *= 2
        alpha[5] = 1e-5
        vm = _isotropic_vm(np.eye(4), strain*0, np.full(4, 16.), alpha, 28e9)
        np.testing.assert_allclose(vm, np.sqrt(7)*28e9*16e-5)

    def test_tensor_peak_box(self):
        from benchmarks.thermal_peak_replay import compare, sample
        result = sample(self.data)
        original = solve(self.data)["mechanics"]["stress_extrema"]["cells"]
        for cell,zero,wide in zip(original,result["ties"],result["band"],strict=True):
            tensor = cell["von_mises_max"]["tensor_peak"]
            self.assertNotIn("near_peak",tensor)
            for row in (zero,wide):
                peak = dict(row["tensor"])
                bounds = peak.pop("near_peak")["point_outer_m"]
                self.assertEqual(peak,tensor)
                for x,(a,b) in zip(peak["point_m"],bounds,strict=True):
                    self.assertTrue(a <= x <= b)
            np.testing.assert_allclose(wide["tensor"]["near_peak"]["point_outer_m"][0],
                                       [0.,.02],atol=1e-14,rtol=0.)
        self.assertTrue(all(not any(row.values()) for row in compare(result,result).values()))
        with self.assertRaises(ValueError):
            compare(result,dict(result,case={}))
