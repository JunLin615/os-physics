import unittest

import numpy as np

from benchmarks.matrix_softening import case, reference
from benchmarks.softening import case as rail
from os_physics import solve


class MatrixSoftening(unittest.TestCase):
    def test_rotated_coupling(self):
        for order in (1, 2):
            for angle in (-30., 0., 30.):
                s = solve(case(order, angle))["structure"]
                cut = s["force_sections"]["mid"]
                np.testing.assert_allclose(cut["force_N"][:2]+[cut["moment_Nm"][2]],
                                           reference(angle), atol=1e-8)
                self.assertLess(s["traction_jumps"]["rms_Pa"], 1e-6)

    def test_nonuniform_equivalence(self):
        model = rail()
        base = solve(model)["structure"]
        law = model["structure"]["materials"][0]["stiffness_law"]
        # nu=0 gives G=E/2.
        b = law.pop("slope_per_K")
        law["slope_Pa_K"] = (70e9*b*np.diag([1., 1., 1., .5, .5, .5])).tolist()
        updated = solve(model)["structure"]
        for key in ("displacement_m", "mid_displacement_m", "stress_Pa"):
            np.testing.assert_allclose(updated[key], base[key], atol=1e-7 if key == "stress_Pa" else 1e-16)

    def test_coupled_endpoints(self):
        model = case()
        law = model["structure"]["materials"][0]["stiffness_law"]
        matrix = np.zeros((6, 6))
        matrix[0, 1] = 3e9
        law["slope_Pa_K"] = matrix.tolist()
        with self.assertRaisesRegex(ValueError, "symmetric"):
            solve(model)
        matrix[1, 0] = 3e9
        law["slope_Pa_K"] = matrix.tolist()
        # Positive diagonal entries alone miss the indefinite endpoint.
        with self.assertRaisesRegex(ValueError, "positive definite"):
            solve(model)
