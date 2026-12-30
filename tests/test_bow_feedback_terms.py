"""Separate contributions of face, interior and lateral heating."""
import unittest

import numpy as np

from benchmarks.bow_feedback_terms import request
from os_physics import solve


class FeedbackTerms(unittest.TestCase):
    def setUp(self):
        self.case = request(1, 1)
        self.spec = self.case["switch"]
        del self.spec["grid"]
        self.spec.update(duration_us=.05, ends_us=[.02, .08], thermal_degree=3, lateral_degree=2)

    def terms(self):
        out = solve(self.case)["switch"]
        self.assertNotIn("feedback_terms_rad", out["frozen"]["windows"][0])
        values = np.array([[row["feedback_terms_rad"][k]
                            for k in ("face_linear", "interior", "lateral")]
                           for row in out["coupled"]["windows"]])
        np.testing.assert_allclose(values.sum(axis=1), out["feedback_rad"], atol=2e-15, rtol=0)
        return values

    def test_basis(self):
        modal = self.terms()
        self.assertTrue(np.all(abs(modal[1]) > 1e-12))
        del self.spec["thermal_degree"], self.spec["lateral_degree"]
        self.spec.update(grid=dict(cells=1, order=3, heat_cells=1, heat_order=3))
        np.testing.assert_allclose(self.terms(), modal, rtol=0, atol=2e-15)

    def test_mean_only(self):
        self.spec.update(thermal_degree=1, lateral_degree=0)
        values = self.terms()
        np.testing.assert_array_equal(values[:, 1:], 0.)
        self.assertGreater(abs(values[1, 0]), 1e-12)

    def test_windows(self):
        del self.spec["thermal_degree"], self.spec["lateral_degree"]
        self.spec.update(grid=dict(cells=[1, 1, 2], order=2, heat_cells=[1, 2, 3], heat_order=1))
        a, b = self.terms()
        self.spec["ends_us"] = [.08]
        total, = self.terms()
        np.testing.assert_allclose((a+3*b)/4, total, atol=2e-15, rtol=0)

    def test_controls(self):
        self.spec["split_feedback"] = 1
        with self.assertRaises(ValueError):
            solve(self.case)
        self.spec.update(duration_us=0., split_feedback=True)
        with self.assertRaises(ValueError):
            solve(self.case)
        self.spec.update(split_feedback=False)
        row = solve(self.case)["switch"]["coupled"]["windows"][0]
        self.assertNotIn("feedback_terms_rad", row)

    def test_no_interior_bubbles(self):
        self.spec["thermal_degree"] = 1
        values = self.terms()
        np.testing.assert_array_equal(values[:, 1], 0.)
        self.assertGreater(abs(values[1, 2]), 1e-12)
