import unittest

import numpy as np

from benchmarks.fixture_flux import _brick
from benchmarks.fixture_local import stress_path
from benchmarks.fixture_transfer import SIZE


class Variance(unittest.TestCase):
    def test_linear_gradient(self):
        # u_x=a*x², sigma_xx=3*mu*2*a*x. n equal segments each
        # have 1/n² of the whole variance even without any stress jump.
        for n in (1, 2, 3):
            shape = (n, 1, 1)
            xyz = _brick(shape, 3)[0]
            motion = dict(displacement_m=xyz[:, :1]**2*[1e-4, 0., 0.])
            path = np.array([[0., .31, .21], [1., .31, .21]])*SIZE
            total = (84e9*2e-4*SIZE[0])**2/12
            for line in (path, path[::-1]):
                row = stress_path(line, "Q2", shape, np.zeros(len(xyz)), motion)
                self.assertAlmostEqual(row["within_variance_Pa2"][0][0]/total, 1/n**2)
                self.assertAlmostEqual(row["between_variance_Pa2"][0][0]/total, 1-1/n**2)
                self.assertAlmostEqual(row["std_stress_Pa"][0][0]**2/total, 1.)
            path[:, 1] = 0.
            failed = stress_path(path, "Q2", shape, np.zeros(len(xyz)), motion)
            self.assertIn("unresolved", failed)
            self.assertNotIn("within_variance_Pa2", failed)
            self.assertNotIn("between_variance_Pa2", failed)
