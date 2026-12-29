import unittest

from benchmarks.bath_slope_fit import case
from os_physics.identify import _observe, solve


class SlopeFitTests(unittest.TestCase):
    def test_unequal_spans_and_rigid_motion(self):
        model = dict(structure=dict(nodes_m=[[x,1,2] for x in (0.,1.,3.,4.)]))
        for slope in (0., 1e-4):
            result = dict(structure=dict(displacement_m=[
                [0,0,.01+slope*x+x*x*1e-5] for x in (0.,1.,3.,4.)]))
            self.assertAlmostEqual(_observe(model, result, "structure/delta_y_rad/0/1/2"),
                                   -3e-5, places=13)
        model["structure"]["nodes_m"][3][1] = 2
        for ids in ("0/2/1", "0/1/1", "0/1/3", "0/1/4"):
            with self.assertRaisesRegex(ValueError, "delta_y_rad"):
                _observe(model, result, "structure/delta_y_rad/"+ids)

    def test_coarse_shear_bias(self):
        result = solve(**case(4, 1))
        self.assertEqual(result["training"][0]["unit"], "rad")
        self.assertLess(result["chi_square"], 1e-8)
        self.assertLess(result["estimates"][0], 1e14)
        self.assertLess(result["holdout"][0]["prediction_z"], -50)
