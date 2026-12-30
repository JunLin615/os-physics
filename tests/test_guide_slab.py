import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve
from os_physics.guide_slab import projection


class HeatDecay(unittest.TestCase):
    def test_integrated_defect(self):
        # Independently integrate the difference from the linear surrogate.
        times = np.array([-1., -.98, -.5, 3.])
        coeff = np.array([-.01, .002, -.001, 0., .0002])
        result = projection(.01, times, 1e-5, -2e-5, coeff)
        x, w = np.polynomial.legendre.leggauss(64)
        x, w = (x+1)/2, w/2
        wave = np.pi*np.arange(1, len(coeff)+1)
        profiles = np.cos(np.outer(wave, x))
        gradient = result["axial_gradient_z_per_m"]
        for i, h in enumerate(np.diff(times)):
            dt = times[i]-times[0]+h*x
            true = -2e-5*(np.exp(-np.outer(dt, .1*wave**2))*coeff) @ profiles
            trial = np.outer((1-x)*gradient[i]+x*gradient[i+1], .01*(x-.5))
            error = np.sqrt(w @ (trial-true)**2 @ w)
            self.assertLess(error, result["axial_strain_error_rms"][i])
            initial = -2e-5*(np.exp(-.1*wave**2*(times[i]-times[0]))*coeff) @ profiles
            self.assertAlmostEqual(gradient[i], (w*initial) @ (x-.5)*1200)

    def test_even_mode_survives_in_error(self):
        out = projection(.01, [0, .1], .001, .002, [0., 1.])
        self.assertEqual(out["axial_gradient_z_per_m"], [0., 0.])
        self.assertGreater(out["spatial_rms"][0], 0.)

    def test_reversal(self):
        case = json.loads((Path(__file__).parents[1]/"examples/guide_slab.json").read_text())
        out = solve(dict(case, degree=4))
        self.assertLess(out["intervals"][0]["offset_m"][1][1], 0.)
        self.assertGreater(out["intervals"][-1]["offset_m"][1][0], 0.)
        self.assertLess(out["offset_m"][1][0], 0.)
        self.assertGreater(out["offset_m"][1][1], 0.)

    def test_invalid(self):
        for a in ([], [True], [[1., 2.]]):
            with self.assertRaises(ValueError):
                projection(.01, [0., 1.], 1e-5, 1e-5, a)
