import unittest

import numpy as np

from benchmarks.solid_gauge import case
from os_physics.patch_motion import strain


class JointGauge(unittest.TestCase):
    def test_quadratic_moments(self):
        data = case()
        # Normal deflection z^2 on a clipped side under density 2z
        # in normalized gauge coordinates. Its best line has slope 6/5.
        for x, u in [(np.array(data["surface"]["nodes_m"]), data["displacement_m"]),
                     (np.array(data["surface"]["nodes_m"])[data["mid_edges"]].mean(axis=1),
                      data["mid_displacement_m"])]:
            z = (x[:, 2]-.003)/.006
            u[1] = np.column_stack((1e-6*z*z, 2e-5*x[:, 1], 0*z)).tolist()
        result = strain(**data, pose=True, clock_pairs_s=[[0,0],[.5,.75],[1,1]])
        fit = result["pose"]
        self.assertAlmostEqual(result["mean_strain"]*1e6, 7.5)
        self.assertAlmostEqual(fit["mean_m"][0]*1e6, .1875)
        self.assertAlmostEqual(fit["mean_rad"][1]*1e6, 75)
        # Var(z²) - slope² Var(z) plus variance from uniform axial strain.
        variance = 1/3-1/4-1.2**2/18 + (.006*20)**2/12
        self.assertAlmostEqual(fit["residual_rms_m"][-1]*1e6, np.sqrt(variance))

    def test_rigid_motion(self):
        for order in (1, 2):
            data = case(order=order)
            points = np.array(data["surface"]["nodes_m"])
            omega = np.array([2., -1., 4.])*1e-6
            data["displacement_m"][1] = np.cross(omega, points)
            if order == 2:
                data["mid_displacement_m"][1] = np.cross(omega, points[data["mid_edges"]].mean(axis=1))
            result = strain(**data, pose=True)
            np.testing.assert_allclose(result["pose"]["mean_rad"], omega/2)
            self.assertLess(abs(result["mean_strain"]), 1e-18)
            self.assertLess(result["pose"]["residual_rms_m"][-1], 1e-20)

    def test_gradient(self):
        result = strain(**case(), pose=True)
        self.assertAlmostEqual(result["mean_strain"]*1e6, 70)
        self.assertAlmostEqual(result["pose"]["mean_m"][1]*1e6, .35)
