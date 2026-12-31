from itertools import combinations
import unittest

import numpy as np

from os_physics import curved_contact


def saddle():
    """Two unit square pyramids sheared by z += .1 x + .2 xy."""
    flat = [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0]]
    xyz = flat + [[0, 0, -1]] + flat + [[0, 0, 1]]
    a = [[0, 1, 2], [0, 2, 3]]
    b = [[5, 8, 6], [6, 8, 7]]
    cells = [[4, *f] for f in a]+[[9, *f] for f in b]
    edges = sorted({tuple(sorted(e)) for c in cells for e in combinations(c, 2)})

    def lift(x, y, z):
        return [x, y, z+.1*x+.2*x*y]

    mids = [dict(edge=list(e), point_m=lift(*[(u+v)/2 for u, v in zip(xyz[e[0]], xyz[e[1]])]))
            for e in edges]
    return dict(nodes_m=[lift(*point) for point in xyz], tetrahedra=cells, frame="fixture",
                faces=a, other=b, cylinder=None, graph_axis=[0, 0, 1], curved_edges=mids,
                fixed=list(range(3*(len(xyz)+len(edges)))), material_ids=[0, 0, 1, 1],
                materials=[dict(E_Pa=1e8, nu=.25, k_W_mK=k, capacity_J_m3K=cap)
                           for k, cap in [(2., 5.), (1., 10.)]],
                reference_K=300., initial_K=300., times_s=[0., 1.], interior_level=2,
                kn_Pa_m=1e9, slope_W_m2K_Pa=.001,
                steps=[dict(preload_Pa=2000., generation_W_m3=[3., 3., 0., 0.])])


class GraphContact(unittest.TestCase):
    def test_saddle(self):
        job = saddle()
        r = curved_contact.solve(**job)
        row = r["history"][0]
        # Integrate p*(.1+.2y, .2x, -1) over the unit square.
        np.testing.assert_allclose(row["force_on_a_N"], [400, 200, -2000], atol=1e-10)
        # Independent integration in square coordinates.
        v, w = np.polynomial.legendre.leggauss(12)
        x, y = np.meshgrid((v+1)/2, (v+1)/2)
        area = w @ np.sqrt(1+(.1+.2*y)**2+(.2*x)**2) @ w/4
        self.assertAlmostEqual(r["area_m2"], area, places=7)
        self.assertAlmostEqual(row["conductance_W_K"], 2*area, places=7)
        self.assertAlmostEqual(row["storage_W"], 1.)
        self.assertGreater(row["contact_W"], 0)
        # Unit determinant shear. Integrate the receiving body's P2 field
        # with exact corner and edge averages over each 1/6 m³ tetrahedron.
        temp = np.array(row["temperature_K"])-300.
        ids = {tuple(e): i for i, e in enumerate(r["mid_edges"], 10)}
        stored = 0.
        for c in job["tetrahedra"][2:]:
            mid = [ids[tuple(sorted(e))] for e in combinations(c, 2)]
            stored += 10/6*(temp[mid].sum()/5-temp[c].sum()/20)
        self.assertAlmostEqual(row["contact_W"], stored, places=11)

    def test_rotated(self):
        job = saddle()
        angle = .72
        c, s = np.cos(angle), np.sin(angle)
        rotation = np.array([[1, 0, 0], [0, c, -s], [0, s, c]])
        job["nodes_m"] = job["nodes_m"] @ rotation.T
        for entry in job["curved_edges"]:
            entry["point_m"] = rotation @ entry["point_m"]
        job["graph_axis"] = -rotation[:, 2]
        row = curved_contact.solve(**job)["history"][0]
        np.testing.assert_allclose(row["force_on_a_N"], rotation @ [400, 200, -2000])

    def test_partial(self):
        job = saddle()
        job["other"] = job["other"][:1]
        with self.assertRaisesRegex(ValueError, "incomplete coverage"):
            curved_contact.solve(**job)
        r = curved_contact.solve(**job, overlap_m2=.5)
        self.assertAlmostEqual(r["history"][0]["force_on_a_N"][2], -1000.)
        self.assertGreater(r["area_m2"], .5)

    def test_geometry_errors(self):
        job = saddle()
        edge = next(r for r in job["curved_edges"] if r["edge"] == [0, 2])
        edge["point_m"][2] += .01
        with self.assertRaisesRegex(ValueError, "mismatch"):
            curved_contact.solve(**job)
        edge["point_m"][1] += .01
        with self.assertRaisesRegex(ValueError, "midpoint"):
            curved_contact.solve(**job)
        job["graph_axis"] = [0, 0, 2]
        with self.assertRaisesRegex(ValueError, "unit graph_axis"):
            curved_contact.solve(**job)
