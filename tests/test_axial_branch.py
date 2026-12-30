import math
import unittest

import numpy as np
from scipy.integrate import quad

from benchmarks.axial_branch import check
from benchmarks.axial_defect import FMAX, H


class Branch(unittest.TestCase):
    def test_image_transform(self):
        # Include appreciable reflections in the slow norm as well as the
        # rapidly decaying norm used for existence. x² = rate * age.
        for rate in (.025, 1., 10000.):
            def images(x):
                return math.exp(-x*x)*(1+2*sum(
                    math.exp(-40*rate*j*j/(x*x)) for j in range(1, 81)))
            direct = 2*quad(images, 0., 8., epsabs=1e-13, epsrel=1e-13)[0]/math.sqrt(math.pi*1e7*rate)
            self.assertAlmostEqual(check(rate)["tip_factor"]/(4000+100*FMAX),
                                   direct, delta=1e-15)

    def test_branch(self):
        r = check()
        self.assertTrue(r["sufficient"])
        self.assertLess(r["physical_max_K"], 321)
        self.assertLess(r["flux_factor"], .8)
        self.assertAlmostEqual(r["static_factor"],
                               400*321*2e-7/np.linalg.eigvalsh(H)[0])
        self.assertFalse(check(10.)["sufficient"])
        for rate in (-1., 0., np.inf):
            with self.assertRaises(ValueError):
                check(rate)

    def test_persistent_shape(self):
        from benchmarks.axial_continuum_bound import study
        from benchmarks.axial_three_flux import study as forward
        common = forward(16, post=True, gap_nm=4.)
        repeated = forward(16, post=True, gap_nm=[4.]*3)
        self.assertEqual(common["snapshots"], repeated["snapshots"])
        shape = [[-.01, 0., .01], [.01, 0., -.01]]
        r = study(32, match=True, gap_nm=4., shape_nm=shape, adaptive=True, limit=.1)
        self.assertGreaterEqual(r["checked_s"], 5.)
        # At 5 s the loaded left rod also moves the central datum.
        live = r["snapshots"][0]["static"]
        self.assertGreater(live["compression_N"][0][0], 0.)
        self.assertGreater(live["clearance_nm"][1][0], 0.)
        # At the detached initial state the same tilts affect only the ends.
        from benchmarks.axial_snapshot import classify
        a = classify([0.]*3, [[300.]*3]*2, 4+np.array(shape), 0.)
        widths = np.ptp(a["clearance_nm"], axis=1)
        np.testing.assert_allclose(widths-widths[1], [.02, 0., .02], atol=1e-9)
        for invalid in ([], [[0, 0]], [[-5, 0, 0]], [[0, np.nan, 0]]):
            with self.assertRaises(ValueError):
                study(16, gap_nm=4., shape_nm=invalid)
