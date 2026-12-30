import unittest

import numpy as np

from benchmarks.shoe_partner_history import audit, crossing
from os_physics.contact_partner import normal


class CommonHistory(unittest.TestCase):
    def test_uniform_shift_return(self):
        yz = np.array([[0., 0.], [1., 0.], [0., 1.], [1., 1.]])
        faces = [[0, 1, 3], [0, 3, 2]]
        a = np.column_stack([np.ones(4), yz])
        rows = []
        for shift in (0., .2, 0.):
            b = np.column_stack([np.zeros(4), yz+[shift, 0.]])
            partner = dict(shoe_xyz_m=a, platen_xyz_m=b, kn_Pa_m=1., kt_Pa_m=10.,
                           clipped=normal(yz, faces, a, faces, b, 1.))
            rows.append(dict(partner=partner, mu=.2, yz_m=yz.tolist(), local_faces=faces,
                             force_N=[0.]*3, cap_margin_N=0.))
        for count, force, cap in ((2, .16, 0.), (3, -.16, .04)):
            r = audit(rows[:count])
            self.assertAlmostEqual(r["known_active_m2"], .8)
            self.assertAlmostEqual(r["known_compression_N"], .8)
            self.assertAlmostEqual(r["missing_cap_N"], cap)
            np.testing.assert_allclose(r["known_shear_N"], [force, 0.], atol=1e-14)

    def test_sparse_crossing(self):
        rows = crossing()
        for count in (2, 3):
            r = audit(rows[:count])
            self.assertLess(r["original_margin_N"], -.4)
            self.assertLessEqual(np.linalg.norm(r["known_shear_N"]), .2*r["known_compression_N"])
        self.assertGreater(r["missing_cap_N"], .06)
        self.assertLess(r["missing_cap_N"], .062)
