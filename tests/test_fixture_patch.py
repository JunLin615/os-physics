import unittest

import numpy as np

from benchmarks.fixture_patch import case
from os_physics.project import run


class FixturePatch(unittest.TestCase):
    def test_matched_laws(self):
        uniform, local = case(False), case(True)
        self.assertEqual(uniform["model"],local["model"])
        self.assertAlmostEqual(uniform["slope_W_m2K_N"]*16e-6,local["slope_W_m2K_Pa"])
        lumped = run(uniform,"stop_bath")
        patch = run(local,"stop_patch")
        def tilt(row):
            a = row["result"]["anchors"]
            return (a["left"]["mean_displacement_m"][2]-a["right"]["mean_displacement_m"][2])/.008
        self.assertLess(tilt(lumped),0.)
        self.assertGreater(tilt(patch),0.)
        # Reconstruct each temperature from physical xy coordinates and
        # triangle corners, without reading the assembled thermal matrix.
        data = patch["result"]
        fields = data["fields"]
        x = np.asarray(data["case"]["structure"]["nodes_m"])
        t = np.asarray(fields["temperature_K"])
        shoe = data["anchors"]["shoe"]
        points = np.array(patch["points_m"])
        values = []
        for triangle, block in zip(shoe["triangles"],np.split(points,len(shoe["triangles"]))):
            xy = x[triangle,:2]
            coeff = np.linalg.solve(np.column_stack((xy,np.ones(3))),t[triangle])
            values.extend(block[:,:2]@coeff[:2]+coeff[2])
        w = np.array(patch["area_weights_m2"])
        p = np.array(patch["pressure_Pa"])
        h = 2500.+.4*p
        self.assertAlmostEqual(w@h,16e-6*(2500.+25000.*patch["compression_N"]))
        self.assertAlmostEqual(w@(h*(np.array(values)-299.)),patch["heat_W"])
        self.assertAlmostEqual(w[p>0].sum(),shoe["stop_resultant"]["active_area_m2"],places=13)
        self.assertLess(abs(fields["balance_W"]),1e-9)

    def test_refinement_keeps_registration(self):
        base = case()
        refined = case(plane=2, layers=2)
        self.assertEqual(refined["model"]["parts"]["plate"]["shape"], [20,4,2])
        self.assertEqual(base["model"]["anchors"], refined["model"]["anchors"])
        self.assertAlmostEqual(refined["slope_W_m2K_Pa"], .4)

    def test_paired_bath_scan(self):
        from unittest.mock import patch
        from benchmarks.fixture_patch import scan
        # Linear manufactured tilt with two displaced zeros. Paired differences
        # stay positive even though both marginal ranges straddle zero.
        def response(local, bath_K, **settings):
            self.assertEqual(settings, dict(plane=2))
            return dict(tilt_rad=1e-6*(bath_K-299.+.01*local))

        with patch("benchmarks.fixture_patch.summarize", side_effect=response):
            summary = scan(.02, plane=2)["sampled"]
            self.assertEqual(summary["local_minus_uniform"]["sign"], "positive")
            for law in ("uniform", "local"):
                self.assertEqual(summary[law]["sign"], "unresolved")
            self.assertEqual(summary["uniform"]["zero_samples_K"], [299.])
            self.assertAlmostEqual(summary["local"]["sign_changes"][0]["linear_zero_K"], 298.99)
            for error in (0, -1, 299, float("inf"), 1e-20):
                with self.assertRaises(ValueError):
                    scan(error)

    def test_refined_zero_feedback(self):
        # At h=2500 and bath=299 K the analytic gradient is 25 K/m,
        # including every free node under and outside the shoe.
        request = case(plane=2, slope=0.)
        out = run(request, "stop_patch")
        fields = out["result"]["fields"]
        z = np.asarray(out["result"]["case"]["structure"]["nodes_m"])[:,2]
        np.testing.assert_allclose(fields["temperature_K"], 300.+25.*z, rtol=0., atol=1e-9)
        self.assertAlmostEqual(out["heat_W"], .04)
        self.assertAlmostEqual(sum(row["heat_W"] for row in fields["thermal_baths"]), .4)

        # One extra integration subdivision recovers the refined physical
        # pressure samples on the coarser footprint, up to permutation.
        coarse = run(case(plane=1, depth=2, slope=0.), "stop_patch")
        def rule(data):
            return sorted((*np.round(x, 14), round(w, 18))
                          for x,w in zip(data["points_m"], data["area_weights_m2"]))
        self.assertEqual(len(rule(out)), 384)
        self.assertEqual(rule(out), rule(coarse))

    def test_reflected_fixture(self):
        original = case()["model"]["anchors"]
        for axis, length in enumerate((.020, .008)):
            req = case(reflect="xy"[axis], slope=0.)
            anchors = req["model"]["anchors"]
            for name, a in original.items():
                b = anchors[name]
                self.assertEqual(a.get("stop"), b.get("stop"))
                self.assertEqual(a.get("fixed_axes"), b.get("fixed_axes"))
                for key in ("point_m", "window_m"):
                    if key in a:
                        mapped = np.array(b[key], dtype=float)
                        mapped[..., axis] = length-mapped[..., axis]
                        np.testing.assert_allclose(np.sort(np.atleast_2d(mapped), axis=0),
                                                   np.sort(np.atleast_2d(a[key]), axis=0), rtol=0., atol=1e-15)
            out = run(req, "stop_patch")
            self.assertAlmostEqual(out["heat_W"], .04)
            self.assertAlmostEqual(out["result"]["fields"]["thermal_baths"][0]["heat_W"], .36)
        with self.assertRaises(ValueError):
            case(reflect="z")
