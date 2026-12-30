from collections import Counter
from itertools import combinations
import unittest

import numpy as np

from benchmarks.feedback_solid_even import L, study, symmetric_prism


class SymmetricPrism(unittest.TestCase):
    def test_conforming_reflection(self):
        with self.assertRaises(ValueError):
            symmetric_prism(3, 2)
        for n in (2, 4, 6):
            case = symmetric_prism(n, 3)
            body = case["structure"]
            x = np.array(body["nodes_m"])
            ids = {tuple(p): i for i, p in enumerate(x)}
            swap = [ids[y, x0, z] for x0, y, z in x]
            cells = np.array(body["tetrahedra"])
            volumes = np.linalg.det(x[cells[:, 1:]]-x[cells[:, :1]])/6
            self.assertTrue((volumes > 0).all())
            self.assertAlmostEqual(volumes.sum()/L**3, .5)
            raw = {tuple(sorted(cell)) for cell in cells}
            self.assertEqual(raw, {tuple(sorted(swap[j] for j in cell)) for cell in cells})
            faces = Counter(tuple(sorted(f)) for c in cells for f in combinations(c, 3))
            self.assertEqual(set(faces.values()), {1, 2})
            boundary = [f for f, count in faces.items() if count == 1]
            self.assertEqual(len(boundary), 2*n*n+6*n*3)
            self.assertEqual({f for f in boundary if (x[list(f), 2] == 0.).all()},
                             {tuple(sorted(f)) for f in case["triangles"]})

    def test_quadrature_breaks_mesh_symmetry(self):
        row, = study(rises=(17.,))["rows"]
        self.assertLess(row["max_abs_W"]["conduction"], 1e-12)
        self.assertLess(row["rebuilt_motion_change_m"], 1e-16)
        self.assertAlmostEqual(row["max_abs_W"]["clipping"], 6.2834e-5, delta=1e-9)
