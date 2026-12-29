import unittest

import numpy as np

from benchmarks.front_audit import audit
from os_physics.contact_heat import front


class ContactFront(unittest.TestCase):
    def test_linear_strip(self):
        x = np.array([[0., y, z] for y in (0., 1.) for z in (0., 1.)])
        stop = dict(faces=[[0, 1, 2], [1, 2, 3]], gap_m=.5, stiffness_N_m3=6., normal=[2, 0, 0])
        u = np.zeros_like(x)
        u[:, 0] = x[:, 1]
        row = front(x, stop, u, 300.+x[:, 1], 300., 2., 1.)
        self.assertAlmostEqual(row["active_area_m2"], .5)
        self.assertAlmostEqual(row["energy_J"], .125)
        self.assertAlmostEqual(row["conductance_W_K"], 2.5)
        self.assertAlmostEqual(row["heat_W"], 1.75)
        np.testing.assert_allclose(row["force_N"], [-.75, 0., 0.])
        np.testing.assert_allclose(row["moment_Nm"], [0., -.375, .625])
        with self.assertRaises(ValueError):
            front(x, stop, u, [300.], 300., 1.)

    def test_free_rows(self):
        coarse, fine = audit(), audit(depth=2)
        self.assertLess(fine["area_mm2"][-1], fine["area_mm2"][0]-.8)
        self.assertLess(abs(fine["balance_J"]), 1e-10)
        self.assertLess(fine["peak_feedback_error_N"], 1e-8)
        for key in ("heat_minus_cut_J", "work_minus_cut_J", "peak_force_error_N"):
            self.assertLess(abs(fine[key]), .03*abs(coarse[key]))
