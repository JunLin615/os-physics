import unittest

import numpy as np

from benchmarks.shoe_cut import compare
from os_physics.contact_heat import operator


class ContactHeat(unittest.TestCase):
    xyz = [[0, 0, 0], [1, 0, 0], [0, 1, 0]]

    def test_clipped_triangle(self):
        # At x+y=1/2 pressure changes sign, leaving area 1/8 and mean 1/3.
        B = operator(self.xyz, [[0, 1, 2]], [1, -1, -1], 1.)
        self.assertAlmostEqual(B.sum(), 1/24)
        C = operator(self.xyz, [[2, 0, 1]], [-1, 1, 1], 1.)
        self.assertAlmostEqual(C.sum()-B.sum(), 1/6)
        self.assertGreater(np.linalg.eigvalsh(C.toarray()).min(), 0.)

    def test_open_background(self):
        B = operator(self.xyz, [[0, 1, 2]], [0, -1, 0], 1., 2.)
        np.testing.assert_allclose(B.toarray(), (1+np.eye(3))/12)
        with self.assertRaises(ValueError):
            operator(self.xyz, [[0, 1, 2], [2, 1, 0]], [1]*3, 1.)

    def test_slices(self):
        result = compare()
        self.assertAlmostEqual(result["conductance_W_K"], .3969)
        self.assertLess(abs(result["integration_error_J"]), 1e-10)
        self.assertLess(result["max_error_K"], 1e-9)

    def test_assembly_ledger(self):
        from benchmarks.free_shoe import reference
        from benchmarks.shoe_assembly import request
        from os_physics import solve
        model = request()
        result = solve(model)
        _, heat, temperature = reference(model["structure"], 8)
        self.assertAlmostEqual(sum(row["bath_J"][0] for row in result["intervals"]), heat)
        np.testing.assert_allclose(result["temperature_K"], temperature, rtol=0., atol=1e-9)
        law = model["thermal_baths"][0]["h_W_m2K"]
        law["signed_Pa"] = [-1.]*len(temperature)
        with self.assertRaisesRegex(ValueError, "positive total"):
            solve(model)
