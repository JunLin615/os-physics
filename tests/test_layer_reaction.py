import unittest

import numpy as np

from benchmarks.layer_balance import assemble
from benchmarks.layer_reaction import study
from benchmarks.layer_spatial import model_for


class ReactionReplay(unittest.TestCase):
    def test_identical_affine_field(self):
        model, grid = model_for(2, 1, True)
        profile = [10., 12., 14.]
        values = 10+200*np.array(grid["nodes_m"])[:, 0]
        a = assemble(grid, model["mechanics"], profile)
        b = assemble(grid, model["mechanics"], values, nodal=True)
        np.testing.assert_allclose(a[3], b[3], atol=1e-11)
        np.testing.assert_allclose(a[4], b[4], atol=1e-16)
        for k in a[5]:
            np.testing.assert_allclose(a[5][k], b[5][k], atol=1e-5)

    def test_nonmatching(self):
        result = study(1, False)
        for row in result["replays"]:
            self.assertLess(row["max_component_error_N"], 1e-8)
            self.assertLess(max(map(abs, row["net_N"])), 1e-8)
            self.assertTrue(-4.15 < row["change_N"] < -4.13)
        self.assertLess(abs(result["exact_minus_sparse_N"]), 1e-8)
