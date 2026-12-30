import unittest

import numpy as np

from benchmarks.shoe_partner_feedback import _motion
from benchmarks.shoe_partner_moments import moments, slab_grid
from benchmarks.shoe_partner_square import motion
from benchmarks.shoe_partner_temperature import layout


class Direct(unittest.TestCase):
    def test_affine_mechanical_loads(self):
        x, yz, *_ = layout(motion(.002, "reset"))
        coarse = np.r_[x @ [1., 2., -3.], yz @ [3., 4.]]
        cells = []
        for shoe in (True, False):
            p = np.array(slab_grid(3, shoe, 2)["nodes_m"])
            fine = p @ ([1., 2., -3.] if shoe else [0., 3., 4.])
            cells.extend(moments(3, 2, shoe)[0] @ fine)
        opts = dict(seed=None, tolerance=1e-10, reentry="reset", alpha_per_K=1e-5)
        ref, = _motion([0.], [coarse[:8]], [coarse[8:]], **opts)
        vectors = []
        row, = _motion([0.], None, None, **opts, cell_path_K=[cells], free_residuals=vectors)
        self.assertEqual(vectors[0].shape, (24,))
        self.assertEqual(abs(vectors[0]).max(), row["residual_N"][-1])
        self.assertLess(row["residual_N"][-1], 1e-10)
        for group, keys in (("structure", ["displacement_m", "reaction_N", "stress_Pa"]),
                            ("platen", ["face_m", "rear_N", "rotation_rad"])):
            for key in keys:
                np.testing.assert_allclose(row[group][key], ref[group][key], atol=1e-16, rtol=1e-8)
        self.assertNotIn("energy_J", row["platen"])
        self.assertLess(row["platen"]["mean_field_energy_J"], ref["platen"]["energy_J"])

    def test_ambiguous_direct_loads(self):
        for shoe, sheet, field in ((None, None, [0.]*11), (None, None, [np.nan]*12),
                                   ([[0.]*8], None, [0.]*12), (None, [[0.]*4], [0.]*12)):
            with self.assertRaises(ValueError):
                _motion([0.], shoe, sheet, None, 1e-10, "reset", 1e-5, cell_path_K=[field])
