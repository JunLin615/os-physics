import unittest

import numpy as np

from benchmarks.shoe_partner_yield import study


class YieldCuts(unittest.TestCase):
    def test_coarse_error_and_cut(self):
        coarse = study("carried")
        self.assertLess(coarse["error_J"][1], -7e-5)
        for name, expected in (("reset", .02884), ("carried", .02816)):
            r = study(name, split=True)
            np.testing.assert_allclose(r["work_J"], [.03204, expected], atol=1e-14, rtol=0.)
            self.assertLess(max(r["unresolved_cap_N"]), 1e-14)
        self.assertEqual(study(kt_Pa_m=.5)["reference_J"], [0., 0.])
