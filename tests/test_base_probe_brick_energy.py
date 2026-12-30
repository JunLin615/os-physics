import unittest
from unittest.mock import patch

import numpy as np

from benchmarks.base_probe_brick import bricks
from benchmarks.base_probe_brick_energy import assemble, estimate
from benchmarks.base_probe_patch_lag import study


class AssemblyEnergy(unittest.TestCase):
    def test_row_norm_dominates_spectral_error(self):
        n = 1
        row = estimate(n)
        for key, stored, (reference, scale) in zip(
                ("mass_kg", "stiffness_N_m"), assemble(n)[:2], bricks(n)[:2]):
            exact = reference.toarray().astype(np.longdouble)*scale.numerator/scale.denominator
            diff = np.asarray(exact-stored.toarray(), float)
            self.assertLessEqual(np.linalg.norm(diff, 2), row["entries"][key]["row_norm"])
        self.assertAlmostEqual(sum(row["terms"].values()), row["total_m"])
        self.assertGreater(row["total_m"], 0.)

    def test_propagation_into_clock_envelope(self):
        args = dict(n=1, p=2, count=9, per_ms=10, offset=.03, parts=1, slices=2,
                    endpoint=5e-7, defect=True, assembly=True)
        result = study(**args)
        self.assertEqual(result["q2_assembly"], estimate(1))
        with patch("benchmarks.base_probe_brick_energy.estimate", return_value=dict(total_m=1.)):
            wide = study(**args)
        self.assertEqual(len(wide["unresolved"]), 2)
