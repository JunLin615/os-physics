from unittest import TestCase
from math import sqrt, tanh

from benchmarks.stop_diffusion import budget, reference


class StopDiffusion(TestCase):
    def test_backward_euler(self):
        # One step solves a screened Poisson equation with a cosh profile.
        for t in (1.4,10):
            z = .01/sqrt(t*1e-5)
            self.assertAlmostEqual(reference(t,1),10*tanh(z)/z,places=9)

    def test_cancellation(self):
        coarse = budget(8,32)
        fine = budget(16,32)
        self.assertGreater(coarse["thermal_mesh_N"],3*fine["thermal_mesh_N"])
        self.assertLess(fine["time_N"],0)
        self.assertLess(abs(fine["mechanical_remainder_N"]),1e-7)
        self.assertAlmostEqual(fine["reference_N"],4.3544298)
        self.assertGreater(budget(8,32,-.25)["predicted_N"],3)
        self.assertEqual(budget(16,32,-.25)["predicted_N"],0)
