import unittest

import numpy as np

from benchmarks.fixture_flux import _brick
from benchmarks.fixture_local import stress_path
from benchmarks.fixture_feedback import study


class Traction(unittest.TestCase):
    def test_pure_shear_along_principal_direction(self):
        # u_y = a*x². Only xy shear is nonzero and equals 2 mu a x.
        # At 45 degrees the entire traction is normal.
        counts = (3, 1, 1)
        xyz = _brick(counts, 3)[0]
        motion = dict(displacement_m=xyz[:, :1]**2*[0., 1e-4, 0.])
        path = np.array([[.006,.001,.0003],[.008,.003,.0003]])
        for segment in (path, path[::-1]):
            row = stress_path(segment, "Q2", counts, np.zeros(len(xyz)), motion)
            scale = 2*28e9*1e-4
            self.assertAlmostEqual(row["mean_normal_Pa"], scale*.007)
            self.assertAlmostEqual(row["std_normal_Pa"], scale*.002/np.sqrt(12))
            self.assertLess(row["rms_shear_Pa"], 1e-7)
        path[:, 1] = .001
        row = stress_path(path, "Q2", counts, np.zeros(len(xyz)), motion)
        self.assertAlmostEqual(row["mean_normal_Pa"], 0.)
        self.assertAlmostEqual(row["rms_shear_Pa"], scale*np.hypot(.007, .002/np.sqrt(12)))

    def test_reflected_oblique(self):
        path = np.array([[.018,.00271,.00041],[.020,.00295,.00059]])
        row = study("P1", path_m=path, reverse_z=True, trilinear=True)["path"]
        d = path[1]-path[0]
        d /= np.linalg.norm(d)
        self.assertAlmostEqual(row["mean_normal_Pa"], d @ row["mean_stress_Pa"] @ d)
