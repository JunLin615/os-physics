import unittest

import numpy as np

from benchmarks.shoe_remap import compare, transfer
from benchmarks.shoe_stroke_history import history


class Remap(unittest.TestCase):
    def test_crossing_diagonals(self):
        row = compare()
        self.assertNotIn("unresolved", row)
        self.assertEqual(row["before"], row["retained"])
        self.assertGreater(row["restart"]["dissipated_J"], 0.)
        for key, values in row["direct"]["final"].items():
            np.testing.assert_allclose(np.array(values)[row["source"]],
                                       row["restart"]["final"][key], atol=1e-16)
        self.assertAlmostEqual(row["before"]["dissipated_J"]+row["restart"]["dissipated_J"],
                               row["direct"]["dissipated_J"], delta=1e-18)

    def test_opposite_shear(self):
        old = np.array([[[0, 0], [1, 0], [0, 1]], [[1, 0], [1, 1], [0, 1]]])
        # Reflect the diagonal, so both destination triangles mix both states.
        new = old[:, ::-1]*[-1, 1]+[1, 0]
        state = dict(shear_Pa=[-2., 2.], dissipated_J_m2=[1., 3.], slip_m=[.5, .5])
        row = transfer(old, new, state, kt_Pa_m=1.)
        self.assertEqual(row["retained"]["stored_J"], 2.)
        self.assertEqual(row["retained"]["reaction_N"], 0.)
        for j in [0, 1]:
            f = np.array(row["state"]["shear_Pa"])[np.array(row["target"]) == j]
            self.assertEqual(sorted(f), [-2., 2.])
        partial = transfer(old, new[:1], state)
        self.assertIn("unresolved", partial)
        self.assertEqual(partial["old"]["uncovered_m2"], .5)
        self.assertEqual(partial["retained"]["dissipated_J"], 1.)
        missing = transfer(old, new+2, state)
        self.assertIn("unresolved", missing)
        self.assertEqual(missing["retained"]["dissipated_J"], 0.)

    def test_no_silent_clipping(self):
        with self.assertRaises(ValueError):
            history([[0.], [1.]], [1.], [0., 1.], [0., 1.],
                    initial=dict(shear_Pa=[1.], slip_m=[0.], dissipated_J_m2=[1.]))
