import unittest

import numpy as np

from benchmarks.matrix_fit import case
from os_physics.identify import solve


class MatrixFit(unittest.TestCase):
    def test_symmetric_binding_and_strain_contrast(self):
        single = solve(**case(False))
        self.assertEqual(single["rank"], 3)
        self.assertIsNone(single["std"])
        self.assertAlmostEqual(single["holdout"][-1]["error"], -5.625*np.sqrt(3))
        # Equal biaxial thermal strain probes only the two row sums.
        direction = np.array([-1., -1., 1., 0.])
        np.testing.assert_allclose(np.array(single["unresolved_mixed_projector"]) @ direction,
                                   direction, atol=1e-7)
        both = solve(**case())
        self.assertEqual(both["rank"], 4)
        self.assertEqual(both["units"], ["Pa/K"]*3+["rad"])
        np.testing.assert_allclose(both["estimates"], [-1e9, .5e9, .15e9, np.pi/6])
        self.assertLess(both["holdout_chi_square"], 1e-12)

    def test_bad_pair(self):
        data = case()
        run = data["experiments"][0]
        prefix = "structure/materials/0/stiffness_law/slope_Pa_K/"
        run["bindings"][prefix+"1/0"] = "coupling"
        with self.assertRaisesRegex(ValueError, "upper triangle"):
            solve(**data)
        del run["bindings"][prefix+"1/0"]
        run["model"]["structure"]["materials"][0]["stiffness_law"]["slope_Pa_K"][1][0] = 1.
        with self.assertRaisesRegex(ValueError, "symmetric numeric"):
            solve(**data)
