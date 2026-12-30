import unittest

import numpy as np
from scipy.integrate import quad

from os_physics.contact_history import replace_after_release


class ReleaseLoads(unittest.TestCase):
    def release(self, scale, level=0, split=False):
        old = .01*np.array([[[0., 0.], [1., 0.], [0., 1.]]])
        new = .01*np.array([[[0., 0.], [1., 0.], [.5, .5]],
                            [[0., 0.], [.5, .5], [0., 1.]]]) if split else old
        state = dict(shear_Pa=[[5e5, 0.]], slip_m=[1.], dissipated_J_m2=[1e18])
        motion = np.zeros((1, 3, 2))
        motion[0, 1, 0] = scale*.5e-6
        return replace_after_release(old, new, [np.eye(2)], [np.eye(2)]*len(new),
                                     ["a"], ["b"]*len(new), state, 1.e12, [5e5], motion,
                                     release_level=level)

    def test_linear_density(self):
        # Dissipation per area .125*(1+x/L), first moments in P1.
        for split in (False, True):
            row = self.release(-1., split=split)
            lhs = np.sum([a["source_nodal_J"] for a in row["archive"]], axis=0)
            np.testing.assert_allclose(lhs, 6.25e-6*np.array([5., 6., 5.])/12, rtol=1e-13)
            for a in row["archive"]:
                self.assertAlmostEqual(sum(a["target_nodal_J"]), a["release_J"], delta=1e-18)
            self.assertAlmostEqual(lhs.sum(), row["release_J"], delta=1e-18)

    def test_reversal(self):
        # After reversal slip begins at normalized time 2/(1+2x).
        def integrand(x):
            factor = 1-2*x if x <= .5 else (2*x-1)**2/(1+2*x)
            return (1-x)*factor

        ref = .125e-4*quad(integrand, 0., 1., points=[.5])[0]
        coarse, fine = [self.release(2., level)["release_J"] for level in (0, 3)]
        self.assertGreater(abs(coarse-ref), 1e-8)
        self.assertLess(abs(fine-ref), 1e-11)
        with self.assertRaisesRegex(ValueError, "release_level"):
            self.release(1., -1)
