import unittest

import numpy as np

from benchmarks.feedback_solid_fine import kernel, study


class Fine(unittest.TestCase):
    def test_direct_contraction(self):
        for modes in (0, 35, 129):
            for x in (False, True):
                for y in (False, True):
                    opts = dict(odd_x=x, odd_y=y, width=.23)
                    direct = kernel(3, modes, **opts)
                    paired = kernel(3, modes, paired=True, **opts)
                    np.testing.assert_allclose(paired, direct, atol=1e-12, rtol=1e-12)

    def test_local_bracket(self):
        coarse, fine = [study(m, 256) for m in (8, 10)]
        self.assertGreater(coarse["turn"]["incident_W"], 3.995)
        a, b = coarse["candidates"]
        self.assertGreater(b["fixed_mean_K"]-a["fixed_mean_K"], .1)
        self.assertLess(fine["turn"]["incident_W"], 3.995)
        self.assertEqual(fine["candidates"], [])
        self.assertIn("unresolved", study(8, 256, rises=(1., 2.)))
