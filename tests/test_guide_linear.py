import json
from pathlib import Path
import unittest

import numpy as np

from benchmarks.guide_cube_exact import check, integer_matrix
from benchmarks.guide_linear import capture, compare


class LinearChecks(unittest.TestCase):
    def test_cube(self):
        case = json.loads((Path(__file__).parents[1]/"examples/guide_foundation.json").read_text())
        matrix = integer_matrix(case)
        np.testing.assert_array_equal(matrix, matrix.T)
        self.assertEqual(np.count_nonzero(matrix), 2401)
        row = check()
        self.assertEqual(row["missing"], 0)
        self.assertEqual(row["nnz"], row["exact_nnz"]+row["spurious"])
        self.assertLess(row["frobenius_delta_N_m"], row["min_free_eigenvalue_N_m"]*1e-10)

    def test_common_inputs(self):
        case = json.loads((Path(__file__).parents[1]/"examples/stop_guide_path.json").read_text())
        data = capture(dict(case, degree=3, panels=1, pixels=4))
        result = compare(data, data)
        self.assertTrue(all(r["count"] == 0 for r in result["native"].values()))
        for value in result["common_checks"].values():
            self.assertLess(value, 1.e-12)
        perturb = dict(data, X=data["X"].copy())
        perturb["X"][0,0] += .01
        self.assertEqual(compare(perturb,data)["native"]["X"]["count"], 1)
