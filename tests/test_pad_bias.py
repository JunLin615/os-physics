import unittest

import numpy as np

from benchmarks.pad_bias import infer, study


class Zero(unittest.TestCase):
    def test_holdout(self):
        rows = list(study())
        self.assertEqual([r["rank"] for r in rows], [2,3,4,4])
        for r in rows[:2]:
            self.assertNotIn("estimates", r)
            self.assertGreater(r["null_projection_N"]["true"], .7)
            self.assertLess(r["null_projection_N"]["indicated"], 1e-10)
        for r in rows[2:]:
            estimates = r["estimates"]
            self.assertAlmostEqual(estimates["true_N"], r["holdout_N"])
            self.assertAlmostEqual(estimates["indicated_N"], r["holdout_N"]+12.)
            self.assertAlmostEqual(estimates["rest_m"], -.4e-6, places=14)
            self.assertAlmostEqual(estimates["alpha_per_K"], 2e-5, places=14)
            self.assertAlmostEqual(estimates["stiffness_N_m3"]/5e12, 1.)
            self.assertAlmostEqual(r["local_std"]["indicated_N"], np.sqrt(1/3+14**2/8))

    def test_bad_compliance(self):
        r = infer([(0.,1.,1.), (1.,2.,1.)], [(0.,0.,1e-9), (1.,1e-6,1e-9)])
        self.assertIn("nonpositive", r["unresolved"])
        with self.assertRaises(ValueError):
            infer([(0.,1.,0.)], [])
