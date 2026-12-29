import unittest

import numpy as np

from benchmarks.shoe_capacity import compare
from benchmarks.shoe_face import study
from benchmarks.shoe_face_rates import heat_capacity, rates
from benchmarks.shoe_folds import dense_coupon, geometry


class Capacity(unittest.TestCase):
    def test_linear_field_integral(self):
        for n in (1,2,3):
            _, P, volume, _ = dense_coupon(nodal=True, divisions=n)
            x = np.asarray(geometry(n)["nodes_m"])[:,0]/.02
            C = heat_capacity(P, volume, "consistent")
            L = heat_capacity(P, volume, "lumped")
            np.testing.assert_allclose(C.sum(axis=1), L.diagonal())
            self.assertAlmostEqual(C.sum(), 2.)
            # Integral of (x/L)^2 over the rectangular solid is V/3.
            self.assertAlmostEqual(x @ C @ x, 2/3)
            self.assertGreater(x @ L @ x, 2/3)
            self.assertGreater(np.linalg.eigvalsh(C).min(), 0.)
        with self.assertRaises(ValueError):
            rates(scheme="diagonalized")

    def test_instantaneous_balance(self):
        rise = np.arange(8.)+4
        mechanics, P, volume, _ = dense_coupon(nodal=True)
        ds = mechanics(rise, nodal_tangent=True)[3]
        for scheme in ("consistent", "lumped"):
            rate, heat, _ = rates(scheme=scheme)(rise, 290.)
            sensible = 1e6*volume @ (P @ rate)
            work = 2e-5*(volume*(300+P @ rise)) @ (ds @ rate)
            self.assertAlmostEqual(heat, sensible+work, places=11)

    def test_partial(self):
        initial = study()["trials"][1]["end_K"]
        result = compare(initial, 1)
        a, b = result["lumped"], result["consistent"]
        self.assertAlmostEqual(a["initial_heat_J"], b["initial_heat_J"])
        self.assertAlmostEqual(a["holds"][-1]["area_m2"]*1e6, 25.21144, places=4)
        self.assertAlmostEqual(b["holds"][-1]["area_m2"]*1e6, 55.10080, places=4)
