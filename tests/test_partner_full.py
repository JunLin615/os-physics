import unittest

import numpy as np

from benchmarks.shoe_partner_full import loads, crossing


class EdgeForce(unittest.TestCase):
    def test_first_yield(self):
        yz = np.array([[0., 0.], [1., 0.], [0., 1.], [1., 1.]])
        faces = np.array([[0, 1, 3], [0, 3, 2]])
        shoe = np.column_stack([np.ones(4), yz])
        states = [dict(shoe_xyz_m=shoe, platen_xyz_m=shoe+[-1., shift, 0.])
                  for shift in (0., .2, 0.)]
        for name in ("reset", "carried"):
            a, b, _, d = loads(states, yz, faces, 1., 1., .2, 0, 1., name, 1)
            self.assertAlmostEqual(d["entry_cap_N"], .04)
            np.testing.assert_allclose(a+b, 0., atol=1e-14)
            # In the returning strip 0<y<.2, the reset spring has
            # stress -y. Carrying the exit stress +y cancels it.
            if name == "reset":
                self.assertAlmostEqual(a[:, 0].sum(), -.2**2/2)
                self.assertAlmostEqual(yz[:, 0] @ a[:, 0], -.2**3/3)
            else:
                np.testing.assert_allclose(a, 0., atol=1e-14)

    def test_explicit_rule(self):
        with self.assertRaises(ValueError):
            crossing(reentry="reset")
        with self.assertRaises(ValueError):
            crossing(resident_level=0, reentry="unknown")
