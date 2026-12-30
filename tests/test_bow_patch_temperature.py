"""Co-located thermal response and mechanical sensor checks."""
import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve
from os_physics._bow_patch_rows import temperature


class PatchTemperature(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/bow_switch.json").read_text())
        self.case["degree"] = 3
        self.spec = self.case["switch"]
        self.spec.update(patch_temperature=True, thermal_degree=3, lateral_degree=2, ends_us=[.025])

    def test_face_polynomials(self):
        # Independent, even x²y² on a one-metre square. Use odd and even node counts.
        grid = dict(heat_cells=[3, 2, 1], heat_order=[3, 2, 2])
        read = temperature(grid, 1., [.25, .2, .3], 1, 0)
        def coefficients(n):
            nodes = np.linspace(-.5, .5, n+1)
            return np.r_[1/12, nodes[:n//2]**2-nodes[n//2]**2]
        delta = np.kron(coefficients(9), np.kron(coefficients(4), [2., 3., 1e4]))
        out = read(delta)
        for name, offset in (("center", 0.), ("outer", .25)):
            expected = (offset**2+.2**2/12)*(.3**2/12)*np.array([2., 3.])
            np.testing.assert_allclose(out[name], expected, rtol=0, atol=1e-16)

    def test_basis_change(self):
        for duration in (0., .05):
            self.spec["duration_us"] = duration
            global_run = solve(self.case)["switch"]
            options = dict(self.spec, grid=dict(cells=1, order=3, heat_cells=1, heat_order=3))
            del options["thermal_degree"], options["lateral_degree"]
            nodal = solve(dict(self.case, switch=options))["switch"]
            for run in (nodal, global_run):
                zero = run["frozen"]["windows"][0]["end_patch_delta_K"]
                self.assertEqual(zero, dict(center=[0., 0.], outer=[0., 0.]))
            for name in ("center", "outer"):
                a, b = (r["coupled"]["windows"][0]["end_patch_delta_K"][name]
                        for r in (nodal, global_run))
                np.testing.assert_allclose(a, b, rtol=0, atol=1e-11)
                self.assertNotEqual(a[0], a[1])

    def test_controls(self):
        with self.assertRaises(ValueError):
            solve(dict(self.case, patches_m=None))
        self.spec["patch_temperature"] = 1
        with self.assertRaises(ValueError):
            solve(self.case)

    def test_window_additivity(self):
        self.spec.update(grid=dict(cells=[1, 1, 2], order=2, heat_cells=1, heat_order=2))
        del self.spec["thermal_degree"], self.spec["lateral_degree"]
        for duration in (0., .05):
            self.spec.update(duration_us=duration, ends_us=[.02, .07])
            a, b = solve(self.case)["switch"]["coupled"]["windows"]
            self.spec.update(ends_us=[.07])
            total, = solve(self.case)["switch"]["coupled"]["windows"]
            for name in ("center", "outer"):
                left, right, all_values = [np.array(row["mean_patch_delta_K"][name])
                                           for row in (a, b, total)]
                np.testing.assert_allclose((2*left+5*right)/7, all_values, rtol=0, atol=1e-11)
                self.assertGreater(abs(all_values-total["end_patch_delta_K"][name]).max(), 1e-6)

    def test_early_time(self):
        # Velocity after a stiffness step grows linearly from rest.
        # Pumped temperature starts in t² so its mean is one third the end value.
        self.spec.update(ends_us=[1e-7])
        row, = solve(self.case)["switch"]["coupled"]["windows"]
        for name in ("center", "outer"):
            mean = np.asarray(row["mean_patch_delta_K"][name])
            end = np.asarray(row["end_patch_delta_K"][name])
            np.testing.assert_allclose(mean/end, 1/3, rtol=1e-6, atol=0)
