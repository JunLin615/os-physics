import unittest

import numpy as np

from benchmarks.slope_axes import case
from os_physics import solve
from os_physics.identify import solve as fit


class SlopeAxes(unittest.TestCase):
    def test_noncoaxial_recovery(self):
        r = fit(**case())
        np.testing.assert_allclose(r["estimates"], [.06, -.02, -np.pi/18, np.pi/6])
        # Propagate independent slope entry errors through atan2(2Kxy,Kxx-Kyy)/2.
        self.assertAlmostEqual(r["std"][-1], .002/.08*np.sqrt(.25+.75/2))
        self.assertAlmostEqual(r["holdout"][1]["predicted"], .03*np.sqrt(3))
        fixed = fit(**case(False))
        self.assertAlmostEqual(fixed["chi_square"], 300.)
        self.assertAlmostEqual(fixed["holdout"][1]["predicted"], 0.)

    def test_matrix_equivalence_and_endpoint(self):
        m = case()["experiments"][0]["model"]
        slope = m["conductivity_law"]["slope_W_mK2"]
        slope[0].update(principal_W_mK2=[.06, -.02, 0.], rotvec_rad=[0., 0., np.pi/6])
        tensor = solve(m)["cell_conductivity_W_mK"]
        slope[0] = [[.04, np.sqrt(3)/50, 0.], [np.sqrt(3)/50, 0., 0.], [0., 0., 0.]]
        np.testing.assert_allclose(tensor, solve(m)["cell_conductivity_W_mK"], atol=1e-12)
        slope[0] = dict(axes=np.eye(3).tolist(), principal_W_mK2=[0., -.1, 0.])
        with self.assertRaisesRegex(ValueError, "positive"):
            solve(m)
