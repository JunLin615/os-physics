import unittest

from benchmarks.release_resistance import collinear
from os_physics.contact_history import unload


class ReversalHeat(unittest.TestCase):
    def run_path(self, shear, motion):
        result = collinear(shear, motion, 5e5, 1e12, 3000., 1000., 3e-5, 1e-5, .001)
        history = dict(shear_Pa=[[shear, 0.]], slip_m=[0.], dissipated_J_m2=[0.])
        loss, = unload(history, 1e12, [5e5], [[motion, 0.]])["dissipated_J_m2"]
        self.assertAlmostEqual(sum(result["deposited_J_m2"]), loss, delta=1e-15)
        return result

    def test_direction_and_onset(self):
        for sign in (-1., 1.):
            fixed = self.run_path(sign*5e5, 0.)
            reversed_path = self.run_path(sign*5e5, sign*1e-6)
            self.assertAlmostEqual(reversed_path["active_s"], .001/3)
            self.assertGreater(fixed["response"]["shares"][0], .5)
            self.assertLess(reversed_path["response"]["shares"][0], .5)
            self.assertNotIn("response", self.run_path(sign*5e5, sign*.5e-6))
            self.run_path(sign*2e5, -sign*.2e-6)

    def test_bad_history(self):
        with self.assertRaises(ValueError):
            collinear(6e5, 0., 5e5, 1e12, 3000., 1000., 3e-5, 1e-5, .001)
