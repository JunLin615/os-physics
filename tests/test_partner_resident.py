import unittest

import numpy as np

from benchmarks.shoe_partner_history import audit, crossing
from benchmarks.shoe_partner_resident import loads
from benchmarks.shoe_strip_pulse import pulse


class CommonBalance(unittest.TestCase):
    def test_translated_unit_square(self):
        yz = np.array([[0., 0.], [1., 0.], [0., 1.], [1., 1.]])
        faces = np.array([[0, 1, 3], [0, 3, 2]])
        shoe = np.column_stack([np.ones(4), yz])
        states = [dict(shoe_xyz_m=shoe, platen_xyz_m=shoe+[-1., shift, 0.])
                  for shift in (0., .2, 0.)]
        a, b, _, missing = loads(states, yz, faces, 1., 10., .2, 0, 1.)
        np.testing.assert_allclose(a.sum(axis=0), [-.16, 0.], atol=1e-14)
        np.testing.assert_allclose(a+b, 0., atol=1e-14)
        self.assertAlmostEqual(missing, .04)
        self.assertAlmostEqual(yz[:, 0] @ a[:, 0], -.16*.6)

    def test_rebalanced_rocking(self):
        rows = crossing(resident_level=0)
        for j, row in enumerate(rows):
            check = audit(rows[:j+1])
            self.assertLess(row["residual_N"][-1], 1e-10)
            self.assertGreaterEqual(row["cap_margin_N"], check["missing_cap_N"]-1e-12)
            np.testing.assert_allclose(row["force_N"][1:], check["known_shear_N"], atol=1e-11, rtol=0.)
            reaction = np.sum(row["partner"]["reaction_N"], axis=0)
            np.testing.assert_allclose(reaction+row["force_N"], 0., atol=1e-12)
        with self.assertRaises(ValueError):
            pulse(rows, 1, 0, fronts=[[-.001, .999, -1.001, -.001]])
