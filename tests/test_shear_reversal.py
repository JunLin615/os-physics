import unittest

import numpy as np

from benchmarks.shear_reversal import case
from os_physics import solve
from os_physics.identify import solve as fit


class ExpansionSlopeAxes(unittest.TestCase):
    def test_same_direction_opposite_temperature_change(self):
        r = fit(**case())
        np.testing.assert_allclose(r["estimates"], [6e-7, -2e-7, np.pi/6])
        for row, factor in zip(r["holdout"], [.94, 1.06]):
            self.assertLess(row["predicted"], -90.)
            self.assertAlmostEqual(row["error"], 0.)
            self.assertAlmostEqual(row["parameter_std"], 70e9/2.46*factor*1e-4*2e-9/.01)
        fixed = fit(**case(False))
        self.assertAlmostEqual(fixed["chi_square"], 30000.)
        self.assertEqual(fixed["holdout"][1]["predicted"], 0.)

    def test_isotropic_reference_and_missing_frame(self):
        m = case()["experiments"][1]["model"]
        mat = m["structure"]["materials"][0]
        del mat["principal_expansion"]
        mat["alpha_per_K"] = 1e-5
        law = mat["alpha_law"]
        law.update(rotvec_rad=[0., 0., -np.pi/6], slope_per_K2=[6e-7, -2e-7, 0.])
        result = solve(m)["structure"]
        self.assertAlmostEqual(result["force_sections"]["mid"]["force_N"][0], 92.65767734799)
        del law["axes"]
        with self.assertRaisesRegex(ValueError, "axes"):
            solve(m)
