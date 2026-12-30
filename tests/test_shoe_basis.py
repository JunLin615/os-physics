import unittest

import numpy as np

from benchmarks.shoe_basis import compare
from os_physics.contact_history import remap


class Basis(unittest.TestCase):
    def test_opposite_states(self):
        row = compare()
        self.assertNotIn("unresolved", row)
        self.assertEqual(row["state"]["shear_Pa"][0], [5e5, 0])
        self.assertEqual(row["state"]["shear_Pa"][2], [-5e5, 0])
        np.testing.assert_allclose(row["retained"]["force_N"], 0., atol=1e-12)
        self.assertAlmostEqual(row["retained"]["stored_J"], 12.5e-6, delta=1e-18)
        self.assertAlmostEqual(row["retained"]["dissipated_J"], 25e-6, delta=1e-18)
        np.testing.assert_allclose(row["direct_Pa"], row["restarted_Pa"], atol=1e-9, rtol=0)

    def test_changed_partner(self):
        row = compare(True)
        self.assertIn("unresolved", row)
        self.assertNotIn("restarted_Pa", row)
        self.assertEqual(row["new"]["uncovered_faces"], [1])
        self.assertAlmostEqual(sum(t["area_m2"] for t in row["rejected"]), 5e-5)
        self.assertEqual(row["target"], [0, 0])

    def test_empty_and_invalid(self):
        cells = np.array([[[0., 0.], [1., 0.], [0., 1.]]])
        axes = np.eye(2)[None]
        state = dict(shear_Pa=[[1., 2.]], slip_m=[0.], dissipated_J_m2=[0.])
        row = remap(cells, cells+2, axes, axes, ["a"], ["a"], state, 1.)
        self.assertIn("unresolved", row)
        self.assertEqual(row["retained"]["force_N"], [0., 0.])
        for bad in (axes[:, ::-1], axes*2, axes*np.nan):
            with self.assertRaisesRegex(ValueError, "orthonormal"):
                remap(cells, cells, axes, bad, ["a"], ["a"], state, 1.)
