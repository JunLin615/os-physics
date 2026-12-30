import unittest

import numpy as np

from benchmarks.thermal_regions import case
from os_physics import solve


class ThermalRegions(unittest.TestCase):
    def test_equal_moments_hide_local_compression(self):
        s, t = case(1), case(-1)
        for key in ("cell_mean_K", "cell_covariance_K", "cell_variance_K2"):
            np.testing.assert_allclose(s[key], t[key], rtol=0., atol=1e-13)
        a, b = solve(s), solve(t)
        for key in ("reaction_N", "mid_reaction_N", "stress_Pa"):
            np.testing.assert_allclose(a[key], b[key], rtol=0., atol=1e-6)
        for sign, result in ((1, a), (-1, b)):
            r = result["thermal_regions"]["inner"]
            self.assertAlmostEqual(r["volume_fraction"], 1/48)
            self.assertAlmostEqual(result["elastic_energy"]["solid_J"], .004396, delta=1e-16)
            # Independently average the four temperatures. The entire
            # region is in a single affine segment of the source.
            u = np.asarray(s["thermal_regions"]["inner"]["barycentric"])[:, 3]
            profile = np.interp(u, np.linspace(0., 1., 7), [0, 1, -4, 6, -4, 1, 0])
            stress = -1.4e6*(10+sign*profile.mean())
            self.assertEqual(stress < -15e6, sign == 1)
            self.assertLess(abs(stress-r["stress_Pa"][0]), r["radius_Pa"][0])
            self.assertEqual(r["radius_Pa"][3:], [0.]*3)

    def test_affine_rise_and_free_expansion(self):
        s = case(1)
        x = np.asarray(s["nodes_m"])[:, 0]
        vertex = 2+100*x[np.asarray(s["tetrahedra"])]
        mean = vertex.mean(axis=1)
        cov = (vertex-mean[:, None])/20
        s.update(cell_mean_K=mean.tolist(), cell_covariance_K=cov.tolist(),
                 cell_variance_K2=(20*(cov**2).sum(axis=1)).tolist(),
                 fixed=[0, 1, 2, 4, 5, 8], midpoint_axes=[])
        r = solve(s)["thermal_regions"]["inner"]
        self.assertAlmostEqual(r["rise_K"], 2+100*r["centroid_m"][0])
        self.assertLess(r["radius_K"], 1e-7)
        np.testing.assert_allclose(r["stress_Pa"], 0., atol=1e-5)

    def test_constant_projection(self):
        s = case(1)
        s.pop("cell_covariance_K")
        s.update(order=1, cell_variance_K2=[4.]*6)
        s["thermal_regions"]["all"] = dict(cell=0, barycentric=np.eye(4).tolist())
        r = solve(s)["thermal_regions"]
        self.assertEqual(r["all"]["radius_K"], 0.)
        self.assertAlmostEqual(r["inner"]["radius_K"], 2*np.sqrt(47))

    def test_bad_region(self):
        s = case(1)
        for a in (np.zeros((4, 4)), np.ones((4, 4))/4, 2*np.eye(4), np.eye(3),
                  2*np.eye(4)-.25):
            with self.assertRaises(ValueError):
                solve(dict(s, thermal_regions=dict(test=dict(cell=0, barycentric=a.tolist()))))
        with self.assertRaises(ValueError):
            solve(dict(s, energy_audit=False, cell_variance_K2=None))

    def test_resolve_hidden_rise(self):
        from benchmarks.thermal_regions import source
        for sign in (1, -1):
            r = solve(source(sign))["thermal_regions"]["inner"]
            self.assertAlmostEqual(r["rise_K"], 10+sign*4.75)
            self.assertAlmostEqual(r["variance_K2"], 3*5**2/80)
            self.assertLess(abs(r["coverage_error"]), 1e-13)

    def test_reverse_clipping_across_kinks_and_mirrored_faces(self):
        from os_physics import mesh, thermal_overlap
        box = dict(size_m=[.02, .01, .01], frame="plate")
        a = mesh.solve([3, 2, 1], **box, mirror_axes="y")
        b = mesh.solve([1, 1, 2], **box, mirror_axes="z")
        rng = np.random.default_rng(8)
        T = rng.normal(size=len(a["nodes_m"]))
        regions = {str(i): dict(cell=i, barycentric=np.eye(4).tolist()) for i in range(12)}
        r = thermal_overlap.solve(a, b, T, 1e6, thermal_regions=regions)
        for i, item in enumerate(r["thermal_regions"].values()):
            self.assertLess(abs(item["coverage_error"]), 1e-13)
            self.assertAlmostEqual(item["rise_K"], r["cell_mean_K"][i], delta=1e-13)
            self.assertAlmostEqual(item["variance_K2"], r["cell_variance_K2"][i], delta=1e-13)
