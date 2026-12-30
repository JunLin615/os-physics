from itertools import product
import unittest

import numpy as np

from benchmarks.axial_snapshot import classify
from benchmarks.axial_defect import H, BETA


class Snapshot(unittest.TestCase):
    def test_manufactured_active_sets(self):
        rng = np.random.default_rng(55)
        for mask in product((False, True), repeat=3):
            active = np.array(mask)
            for _ in range(5):
                force = active*rng.uniform(1, 30, 3)
                slack = (~active)*rng.uniform(10, 100, 3)
                gap = rng.uniform(0, 4)
                true = ((H@force+gap-slack)/400+305)*np.exp(-BETA*force)
                # The true data are displaced from a joint convex combination.
                u = rng.uniform(.1, .9)
                direction = rng.normal(size=3)
                shift = rng.normal(size=3)
                centre = true+.001*shift/np.linalg.norm(shift)
                g = gap/2
                report = classify(rng.uniform(0, 50, 3),
                                  [centre-u*direction, centre+(1-u)*direction],
                                  [gap-u*g, gap+(1-u)*g], .001)
                hits = [r for r in report["sets"] if r["active"] == list(mask)]
                self.assertEqual(len(hits), 1)
                for key, truth in (("compression_N", force), ("clearance_nm", slack)):
                    lo, hi = np.array(hits[0][key]).T
                    self.assertTrue(np.all((lo <= truth) & (truth <= hi)))

    def test_multiple_and_open(self):
        out = classify([0]*3, [[305]*3], [0.], .01)
        self.assertEqual(len(out["sets"]), 8)
        self.assertEqual(out["clearance_nm"][2][0], 0.)
        out = classify([0]*3, [[300]*3], [4.], .001)
        self.assertEqual(len(out["sets"]), 1)
        np.testing.assert_allclose(out["clearance_nm"], [[2003.6, 2004.4]]*3)
        for invalid in (-1., float("nan")):
            with self.assertRaises(ValueError):
                classify([0]*3, [[300]*3], [0.], invalid)
