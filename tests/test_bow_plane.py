"""Separate thermal tensor identities from response comparisons."""
import json
from pathlib import Path
import unittest

import numpy as np

from benchmarks.bow_plane import reference, study
from benchmarks.bow_transient import matrices


class BowPlane(unittest.TestCase):
    def test_matrices(self):
        case = json.loads((Path(__file__).parents[1]/"examples/guide_bow.json").read_text())
        case.update(degree=3, thickness_m=.0007)
        for q, lateral in [(1, 2), (4, 4), (3, 6)]:
            B, C, G = matrices(case, q, lateral)[3:6]
            for x, y in zip((B, C, G), reference(case, q, lateral), strict=True):
                self.assertLess(np.max(abs(x-y)), 1e-13*np.max(abs(y)))
            for x in C, G:
                self.assertGreater(np.linalg.eigvalsh(x)[0], 0.)
            # Uniform temperature has no gradient and loses heat only at faces.
            hot = np.zeros(len(C))
            hot[:2] = 1
            self.assertAlmostEqual(hot @ G @ hot, .02)
            self.assertAlmostEqual(hot @ C @ hot, 2.4e6*.001**2*.0007)

    def test_order(self):
        case = json.loads((Path(__file__).parents[1]/"examples/guide_bow.json").read_text())
        for lateral in (-2, 1, True):
            with self.assertRaises(ValueError):
                matrices(case, 2, lateral)

    def test_local_response(self):
        out = study(2, 2, q=2)
        self.assertLess(out["instant_difference_rad"], 1e-10)
        for run in out["runs"]:
            for row in run["coupled"]:
                self.assertLess(abs(row["balance_J"]), 1e-13)
                self.assertNotEqual(row["end_delta_K"], row["end_center_delta_K"])
