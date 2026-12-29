import unittest

import numpy as np

from benchmarks.axis_alignment import case
from os_physics.identify import solve
from os_physics._elastic import stiffness


class Alignment(unittest.TestCase):
    def test_separate_yaws_and_forced_common_rotation(self):
        r = solve(**case())
        angles = np.deg2rad([15., -10.])
        np.testing.assert_allclose(r["estimates"], angles)
        np.testing.assert_allclose(r["std"], .0025/np.cos(2*angles))
        self.assertAlmostEqual(r["holdout"][0]["predicted"]*1e9, 547.23222932)
        tied = solve(**case(True))
        self.assertGreater(tied["chi_square"], 1e4)
        self.assertLess(tied["holdout"][0]["predicted"], 0.)

    def test_elastic_active_quarter_turn(self):
        mat = dict(axes=np.eye(3), E_Pa=[1e9, 2e9, 3e9], G_Pa=[1e8, 2e8, 3e8], nu=[0.]*3)
        matrix = stiffness(dict(mat, rotvec_rad=[0., 0., np.pi/2]))
        np.testing.assert_allclose(matrix, np.diag([2e9, 1e9, 3e9, 1e8, 3e8, 2e8]), atol=1e-6)
        with self.assertRaisesRegex(ValueError, "rotvec_rad"):
            stiffness(dict(mat, rotvec_rad=[0., np.inf, 0.]))
