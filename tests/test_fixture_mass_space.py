import unittest

import numpy as np

from benchmarks.fixture_mass_space import check, remesh
from benchmarks.fixture_transfer import SIZE, basis, mesh


class MechanicalLayers(unittest.TestCase):
    def test_both_face_temperatures(self):
        run = dict(thermal=(20, 4, 1), mechanical=(10, 2, 2))
        # Independent nonlinear temperatures on both faces.
        thermal = np.sin(np.arange(210.)).reshape(2, 5, 21)
        lower, upper = thermal[:, ::2, ::2]
        for n, reverse in ((1, True), (3, False), (4, True)):
            out = remesh(run, n, reverse)
            nodes = np.asarray(mesh(out["mechanical"], SIZE, "bench")["nodes_m"])
            mapped = basis(nodes, out["thermal"], "P1") @ thermal.ravel()
            z = np.linspace(0., 1., n+1)[:, None, None]
            expected = (1.-z)*lower+z*upper
            np.testing.assert_allclose(mapped.reshape(n+1, 3, 11), expected, atol=1.e-14)
            self.assertEqual(out["reverse_z"], reverse)
        self.assertEqual(run["mechanical"], (10, 2, 2))

    def test_invalid(self):
        for counts in ((20, 4, 2), (21, 4, 1), (20, 5, 1)):
            with self.assertRaises(ValueError):
                remesh(dict(thermal=counts, mechanical=(10, 2, 2)), 1, False)
        for kw in (dict(layers=[0]), dict(betas=[]), dict(tolerance=np.nan)):
            with self.assertRaises(ValueError):
                check(**kw)
