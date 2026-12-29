from unittest import TestCase
from math import exp

from scipy.integrate import quad

from benchmarks.mirror_beam import model
from os_physics import solve


class MirrorBeam(TestCase):
    def test_bow(self):
        # x in mm relative to the plate center. For free thermal strain,
        # reflected OPD = alpha*dT/dz*(x^2+y^2) plus piston.
        moments = [quad(lambda x: x**i*exp(-.5*((x+4)/2)**2),-5,5)[0] for i in range(4)]
        m = [v/moments[0] for v in moments]
        slope = .005*.001*(m[3]-m[1]*m[2])/(m[2]-m[1]**2)
        result = solve(model(32))["anchors"]
        left = result["left"]["mirror"]
        right = result["right"]["mirror"]
        self.assertAlmostEqual(left["path_gradient"][0],slope,delta=1e-7)
        self.assertAlmostEqual(right["path_gradient"][0],-slope,delta=1e-7)
        self.assertLess(abs(result["full"]["mirror"]["path_gradient"][0]),1e-12)
        self.assertAlmostEqual(left["aperture"]["through_fraction"],.682871605)
        self.assertAlmostEqual(left["residual_rms_m"],right["residual_rms_m"],places=13)

    def test_axes_and_history(self):
        from benchmarks.stop_cycle import cycle
        case = cycle(0,0)
        case["mirrors"] = dict(right=dict(wavelength_m=500e-9,
                              gaussian=dict(center_m=[.004,.006],sigma_m=[.002]*2,order=4)))
        out = solve(case)["anchors"]["right"]
        self.assertEqual(out["mirror"]["aperture"]["axes"],"yz")
        self.assertAlmostEqual(out["mirror_history"][2]["piston_m"],-2*(4e-6-277.35849/3.5e8),places=13)
        self.assertEqual(out["mirror_history"][0]["piston_m"],0.)
