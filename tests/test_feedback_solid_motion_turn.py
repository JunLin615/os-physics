import unittest

from benchmarks.feedback_solid_motion_turn import moving, setup, turn


class PrismMotionTurn(unittest.TestCase):
    def test_shifts(self):
        system = setup(4, 2, 3)
        for rise, sign in [(10., 1.), (14., -1.)]:
            fixed = turn(system, rise)
            shifted = moving(system, fixed, 3)
            self.assertLess(shifted["shift_W"], -.001)
            self.assertGreater(shifted["shift_W"], -.003)
            self.assertLess(shifted["singular"][-1], 1e-6)
            self.assertGreater(shifted["singular"][-2], .9)
            self.assertGreater(sign*shifted["power_projection_K_W"]*shifted["curvature_per_K"][-1], .1)
