import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve
from os_physics.guide_slab import projection


class JointThermal(unittest.TestCase):
    def test_space_time_quadrature(self):
        t = np.array([0., 1e-18, .03, .17, 2.])
        modes = np.array([.01, -.001, .0009, 0., .0001])
        out = projection(.01, t, 1e-5, 2e-5, modes, joint=True)
        x, w = np.polynomial.legendre.leggauss(90)
        x, w = (1+x)/2, w/2
        wave = np.pi*np.arange(1,6)
        profiles = np.cos(np.outer(wave,x))
        gradients = out["axial_gradient_z_per_m"]
        for i,h in enumerate(np.diff(t)):
            actual = 2e-5*(np.exp(-np.outer(t[i]+h*x,.1*wave**2))*modes) @ profiles
            chord = np.outer((1-x)*gradients[i]+x*gradients[i+1], .01*(x-.5))
            rms = np.sqrt(w @ (chord-actual)**2 @ w)
            self.assertAlmostEqual(out["joint_rms"][i]/rms,1.,places=11)
            separate = out["spatial_rms"][i]+out["temporal_rms"][i]
            if i == 0:  # Vanishing step, the spatial error alone is sharp.
                self.assertAlmostEqual(rms/separate, 1., places=11)
            else:
                self.assertLess(rms, separate)

    def test_unresolved_initial_layer(self):
        # An even cosine mode with 10^9 decay times in one step.
        out = projection(2*np.pi,[0.,1e9],1.,1.,[0.,1.],joint=True)
        self.assertAlmostEqual(out["joint_rms"][0]*np.sqrt(4e9),1.)
        with self.assertRaises(ValueError):
            projection(.01,[0.,1.],1.,1.,[1.],joint="false")

    def test_uncertainties_still_contribute(self):
        data = json.loads((Path(__file__).parents[1]/"examples/guide_profile.json").read_text())
        result = solve(dict(data, degree=3, panels=1, pixels=8, joint=True,
                            profile_error=dict(node_K=[1e-5]*3,curvature_K_m2=[1.,2.]),
                            diffusivity_range_m2_s=[.95e-5,1.05e-5]))
        thermal = result["thermal"]
        parts = [thermal[key] for key in ("joint_rms","profile_error_rms","diffusivity_rms","tail_rms")]
        np.testing.assert_allclose(np.sum(parts, axis=0), thermal["axial_strain_error_rms"])
        self.assertTrue(np.all(np.asarray(parts)>0))
