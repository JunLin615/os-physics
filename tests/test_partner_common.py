import unittest

import numpy as np

from benchmarks.shoe_partner_common import compare
from test_partner_work import square


class CommonRule(unittest.TestCase):
    def test_unload_return(self):
        # Lower cap at fixed offset. The 0.9 covered area releases
        # its initial elastic storage. Reloading has no relative travel.
        a, b = square([0., .1, 0.])
        _, mid = square([-.5, .1, 0.])
        paths = dict(original=[a, b, a], corrected=[a, mid, b, mid, a])
        for name in paths:
            result = compare(paths, name)
            self.assertAlmostEqual(result["area_m2"], 1.)
            for case in result["cases"].values():
                self.assertAlmostEqual(case["total_J"], .9*.1**2/2)
                np.testing.assert_allclose(case["work_J"], [.0045, 0.], atol=1e-15)
                self.assertLess(case["total_radius_J"], 1e-14)
                self.assertEqual(case["loaded_entry_m2"], 0.)

    def test_edge_return(self):
        a, b = square([-1., .3, 0.])
        case = compare(dict(corrected=[a, b, a]))["cases"]["corrected"]
        self.assertAlmostEqual(case["loaded_entry_m2"], .2)
        self.assertGreater(case["total_J"], 0.)

    def test_reference(self):
        a, b = square([-1., .3, 0.])
        with self.assertRaises(ValueError):
            compare(dict(corrected=[a, b]))
        b["mu"] = .5
        with self.assertRaises(ValueError):
            compare(dict(corrected=[a, b, a]))
