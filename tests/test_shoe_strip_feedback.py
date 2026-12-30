import unittest

import numpy as np

from benchmarks.shoe_strip_feedback import study
from benchmarks.shoe_strip_pulse import pulse
from benchmarks.shoe_strip_transfer import _segment


class ShoeFeedback(unittest.TestCase):
    def test_elastic_motion_does_not_move_deposit(self):
        # 1 MPa pressure gives a 0.2 um elastic range at mu=.2.
        def row(offset, pressure=1e6):
            return dict(yz_m=[[0., 0.], [.01, 0.], [0., .01]], local_faces=[[0, 1, 2]],
                        signed_Pa=[pressure]*3, trial_Pa=[[-offset*1e12, 0.]]*3,
                        mu=.2, ramp=True, restarted=False)

        for first, last, active, expected, loss in (
                (row(0.), row(.1e-6), [0., 1.], [0., 0.], 0.),
                (row(0.), row(.5e-6), [0., 1.], [0., .3e-6], .06),
                (row(0., -1e6), row(.6e-6), [.5, 1.], [.3e-6, .4e-6], .01),
                (row(.1e-6), row(.1e-6, -1e6), [0., .5], [0., .1e-6], .005)):
            def check(face, N, area, path, pressure, energy, *, correction):
                xy = _segment(path, correction, 0, np.asarray(active))
                np.testing.assert_allclose(xy[:, 0]-N[1]*.01, expected, atol=1e-17)
                self.assertAlmostEqual(energy[0]/area, loss)

            _, _, work = pulse([first, last], 1, 0, contact=check, slip=True)
            self.assertAlmostEqual(work.sum()/5e-5, loss)

    def test_hot_cold_and_budget(self):
        for sign in (1, -1):
            result = study(sign*10., bins=1, force_level=0)
            self.assertTrue(result["converged"])
            self.assertLess(sign*result["delta_force_N"][0], -.001)
            heat = result["heat"]
            self.assertLess(sign*heat["shoe_out_J"], -.0001)
            self.assertTrue(heat["pair_exceeded"])
            self.assertEqual(heat["uncovered_J_K"], 0.)
            self.assertEqual(heat["uncovered_J"], 0.)
            for key in ("shoe_defect_J", "platen_defect_J", "exchange_defect_J"):
                self.assertLess(abs(heat["history"][0][key]), 1e-14)
        short = study(iterations=1, force_level=0)
        self.assertFalse(short["converged"])
        self.assertGreater(short["trace"][-1]["error_K"], short["tolerance_K"])
