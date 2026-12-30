import unittest

import numpy as np

from benchmarks.stop_footprint import geometry
from benchmarks.stop_ramp import slab
from benchmarks.stop_volume import compare, projection, rule
from os_physics import solid


class Volume(unittest.TestCase):
    def test_moments(self):
        vertices = .02*np.array([[0, 0, 0, 1], [0, 0, 1, 1], [0, 1, 1, 1]])
        x, w = rule(vertices, 16)
        r = np.arange(1, 4)
        np.testing.assert_allclose(w.sum(axis=1), 1)
        np.testing.assert_allclose((w*x/.02).sum(axis=1), r/4)
        np.testing.assert_allclose((w*(x/.02)**2).sum(axis=1), r*(r+1)/20)
        temp = slab(x.ravel(), np.array([0., 5., 10.]), 32)[1:].reshape(2, 3, -1)
        # Independent composite Simpson integration over the 20 mm span.
        np.testing.assert_allclose((w*(17.5*temp-2*temp**2)).sum(axis=2),
                                   [[31.314699827, 27.447737847, 31.314699827],
                                    [17.738562136, 28.692448316, 17.738562136]],
                                   atol=1e-8, rtol=0)
        with self.assertRaises(ValueError):
            rule(np.array([[0., .01, .02, .02]]), 4)

    def test_affine_load(self):
        s = geometry(1, 1, 0, 3)
        x, force = projection(s, 3)
        nodes = np.asarray(s["nodes_m"])
        params = dict(s["materials"][0])
        law = solid._expansion(params)
        expected = solid._assemble(nodes, s["tetrahedra"], [params], s["material_ids"],
                                   s["fixed"], s["frame"], delta_K=1+400*nodes[:, 0],
                                   alpha_laws=[law])[2]
        np.testing.assert_allclose(force(1+400*x), expected, atol=1e-10, rtol=1e-12)
        with self.assertRaises(ValueError):
            force(12+0*x)

    def test_hidden_curvature(self):
        rows = compare(axial=1, steps=2)["cases"]
        self.assertEqual(rows["nodes"]["midpoint_minus_chord_K"], 0.)
        self.assertLess(rows["volume"]["midpoint_minus_chord_K"], -.1)
        for row in rows.values():
            self.assertEqual(len(row["bisected"]["intervals"]), 4)
            self.assertEqual(len(row["saved"]["intervals"]), 2)
