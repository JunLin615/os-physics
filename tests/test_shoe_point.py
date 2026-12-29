import unittest

import numpy as np

from benchmarks.shoe_point import compare
from benchmarks.shoe_restart import coupon, reference


class InteriorEvent(unittest.TestCase):
    def test_affine_weights_and_switch(self):
        r = compare((2, 2, 1))
        np.testing.assert_allclose(r["weights"], [.02, .61, .37], atol=1e-14)
        self.assertLess(r["signed_Pa"][1], 0.)
        np.testing.assert_allclose(r["switch_s"], [.25669867, .69269574], atol=1e-7)

    def test_node_and_point(self):
        model, node = coupon()
        mesh = model["structure"]
        a = reference(mesh, gap_m=5.15e-6, point_m=mesh["nodes_m"][node])
        b = reference(mesh, gap_m=5.15e-6, watch=node)
        np.testing.assert_allclose(a["switch_s"], b["switch_s"], atol=1e-10, rtol=0)
        for point in ([.019, .005, 0.], [.02, .015, .001]):
            with self.assertRaises(ValueError):
                reference(mesh, point_m=point)
