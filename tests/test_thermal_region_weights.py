import unittest

import numpy as np

from benchmarks.thermal_regions import case
from os_physics import solve


class WeightedRegions(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.source = case(1)

    def test_partition_and_repetition(self):
        a, b = np.eye(4), np.eye(4)
        a[1] = b[0] = [.5, .5, 0., 0.]
        regions = {k: dict(cell=0, barycentric=x.tolist())
                   for k, x in (("a", a), ("b", b), ("c", a[::-1]))}
        r = solve(dict(self.source, thermal_regions=regions,
                       thermal_region_weights=dict(whole=dict(a=.5, b=.5), duplicate=dict(a=1, c=-1))))
        for name, row in r["thermal_region_weights"].items():
            self.assertGreater(row["separate_radius_K"], 0.)
            self.assertEqual(row["radius_K"], 0.)
            self.assertEqual(row["radius_Pa"], [0.]*6)
            self.assertAlmostEqual(row["rise_K"], 10. if name == "whole" else 0.)

    def test_overlapping_corners(self):
        # lambda_i >= 1/4 takes (3/4)^3 of the cell. The common subset
        # has volume (1/2)^3. The centroid difference is (e0-e1)/4.
        regions = {k: dict(cell=0, barycentric=(.75*np.eye(4)+.25*np.eye(4)[i]).tolist())
                   for i, k in enumerate(("top", "side"))}
        s = dict(self.source, thermal_regions=regions,
                 thermal_region_weights=dict(diff=dict(top=1, side=-1)))
        f = .75**3
        for quadratic in (True, False):
            if not quadratic:
                s.pop("cell_covariance_K")
                s["order"] = 1
            r = solve(s)["thermal_region_weights"]["diff"]
            expected = np.sqrt(s["cell_variance_K2"][0]*(2/f-.25/f**2-(2.5 if quadratic else 0.)))
            self.assertAlmostEqual(r["radius_K"], expected)
            self.assertAlmostEqual(r["radius_Pa"][0]/1.4e6, expected)

    def test_different_cells_and_bad_inputs(self):
        inner = self.source["thermal_regions"]["inner"]
        s = dict(self.source, thermal_regions=dict(a=inner, b=dict(inner, cell=1)))
        r = solve(dict(s, thermal_region_weights=dict(diff=dict(a=1, b=-2))))
        diff = r["thermal_region_weights"]["diff"]
        self.assertAlmostEqual(diff["radius_K"], diff["separate_radius_K"])
        for w in ({}, {"diff": {}}, {"diff": {"other": 1}}, {"diff": {"a": True}}):
            with self.assertRaises(ValueError):
                solve(dict(s, thermal_region_weights=w))
