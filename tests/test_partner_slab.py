import unittest

import numpy as np

from benchmarks.shoe_partner_slab import D, T, images, slab


class Slab(unittest.TestCase):
    def test_independent_depth_modes(self):
        # Unit flux at one end. The other end either fixes temperature
        # or admits a constant mode. Bound the missing 1/(n+offset)^2 tail.
        depth = 1e-4
        grid = np.linspace(0., T, 129)
        for back in ("insulated", "fixed"):
            lower, upper = images(grid, depth, back).sum(axis=1)
            j = np.arange(10000)+(1. if back == "insulated" else .5)
            rates = D*(np.pi*j/depth)**2
            scale = 1e4/(1e6*depth)
            value = scale*((T if back == "insulated" else 0.)
                           +2*np.sum(-np.expm1(-rates*T)/rates))
            tail = scale*2*(depth/np.pi)**2/(D*j[-1])
            self.assertLess(lower, value)
            self.assertGreater(upper, value+tail)

    def test_boundary_reversal(self):
        free = slab(plate_m=1e-4, share=.5, panels=256)
        fixed = slab(plate_m=1e-4, share=.5, panels=256, plate_back="fixed")
        self.assertLess(free["shoe_out_J"][1], 0.)
        self.assertGreater(fixed["shoe_out_J"][0], 0.)
        self.assertGreater(free["zero_share"][0], .5)
        self.assertLess(fixed["zero_share"][1], .5)

    def test_equal_split_and_unresolved(self):
        self.assertLess(slab(share=.5, panels=512)["shoe_out_J"][1], 0.)
        row = slab(share=.51, panels=512)
        self.assertFalse(row["excludes_zero"])
        for bad in (dict(panels=True), dict(shoe_m=0.), dict(plate_m=1e-6),
                    dict(plate_back="mixed"), dict(share=-.1)):
            with self.assertRaises(ValueError):
                slab(**bad)
