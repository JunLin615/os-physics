from math import exp, pi, sqrt
import unittest
from scipy.integrate import quad
from os_physics import solve
from benchmarks.clipped_window import window


class Gaussian(unittest.TestCase):
    def test_truncation(self):
        request = window(8)
        out = solve(request)
        aperture = out["aperture"]
        through = 1
        for i in range(2):
            center = request["gaussian"]["center_m"][i]
            sigma = request["gaussian"]["sigma_m"][i]
            def pdf(x):
                return exp(-.5*((x-center)/sigma)**2)/(sqrt(2*pi)*sigma)
            mass = quad(pdf, 0, .01)[0]
            through *= mass
            mean = quad(lambda x:x*pdf(x), 0, .01)[0]/mass
            self.assertAlmostEqual(aperture["centroid_m"][i],mean,places=13)
        self.assertAlmostEqual(aperture["through_fraction"],through,places=13)
        self.assertAlmostEqual(sum(aperture["conditional_weights"]),1.)
        self.assertAlmostEqual(out["readout"]["total"]["angle_rad"][0]*1e6,16)
        self.assertAlmostEqual(out["readout"]["total"]["piston_m"]*1e9,
                               16000*(aperture["centroid_m"][0]+aperture["centroid_error_m"][0]))

    def test_tails(self):
        request = window(4)
        beam = request["gaussian"]
        beam["center_m"][0] = -.018
        low = solve(request)["aperture"]
        beam["center_m"][0] = .028
        high = solve(request)["aperture"]
        self.assertGreater(low["through_fraction"],0)
        self.assertAlmostEqual(low["through_fraction"]/high["through_fraction"],1)
        self.assertAlmostEqual(low["centroid_m"][0]+high["centroid_m"][0],.01)
        beam["center_m"][0] = 1.
        with self.assertRaisesRegex(ValueError, "mass"):
            solve(request)

    def test_reject(self):
        for change in (dict(order=1),dict(sigma_m=[0,1])):
            request = window(4)
            request["gaussian"].update(change)
            with self.assertRaises(ValueError):
                solve(request)
        with self.assertRaisesRegex(ValueError,"omit weights"):
            solve(dict(window(4),weights=[1]*16))
