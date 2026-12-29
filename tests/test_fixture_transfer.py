import unittest

import numpy as np

from benchmarks.fixture_transfer import basis, study, SIZE


class ContactTransfer(unittest.TestCase):
    def test_reproduce_coordinates(self):
        counts = np.array([3, 2, 1])
        points = np.array([[0, 0, 0], [1, 1, 1], [.2, .1, .7], [.8, .9, 0]])*SIZE
        for method, degree, order in (("P1", 1, "F"), ("Q2", 2, "C")):
            axes = [np.linspace(0, h, n+1) for h, n in zip(SIZE, counts*degree)]
            xyz = np.column_stack([a.ravel(order=order) for a in np.meshgrid(*axes, indexing="ij")])
            B = basis(points, counts, method)
            np.testing.assert_allclose(B @ xyz, points, atol=1e-15)
            np.testing.assert_allclose(B @ np.ones(len(xyz)), 1.)
            with self.assertRaises(ValueError):
                basis([[-.001, 0, 0]], counts, method)

    def test_both_directions(self):
        rows = list(study(depth=1))
        self.assertEqual([r["source"] for r in rows], ["Q2", "P1"])
        for r in rows:
            self.assertGreater(r["extra_W"], .001)
            self.assertLess(abs(r["power_W"]-r["coupled_W"]), 1e-8)
            self.assertLess(abs(r["shoe_W"]-r["coupled_shoe_W"]), 1e-8)
            for name, target in r["targets"].items():
                self.assertLess(abs(target["power_error_W"]), 1e-13)
                self.assertLess(np.max(np.abs(target["moment_error_Wm"])), 1e-14)
                self.assertLess(abs(target["balance_W"]), 1e-12)
                if name == r["source"]:
                    self.assertLess(target["max_field_difference_K"], 1e-7)
                    for key in ("temperature_nrad", "flux_nrad"):
                        self.assertLess(abs(target[key]-r["coupled_nrad"]), .001)
                else:
                    self.assertGreater(abs(target["flux_nrad"]-target["temperature_nrad"]), .01)
