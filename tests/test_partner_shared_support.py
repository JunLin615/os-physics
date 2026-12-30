import unittest
from itertools import product
from unittest.mock import patch

import numpy as np

from benchmarks.shoe_partner_common_heat import compare, shared_support
import test_partner_temperature as fixtures


class SharedSupport(unittest.TestCase):
    def test_two_bin_witness(self):
        fixtures.PressureHeating.setUpClass()
        a, b = fixtures.PressureHeating.rows
        paths = {"static": [a, a, a], "moving": [a, b, a]}

        def heat(*args, **kw):
            return dict(moving_platen_bins_J_m2=[[1., 1., 0., 0.]],
                        moving_radius_J_m2=[[.5, .5, 0., 0.]])

        with patch("benchmarks.shoe_partner_common_heat.trace", side_effect=heat):
            result = compare(paths, bins=1, share=.3, order=2)
        audit = result["pairs"][0]["shared_support"]
        self.assertFalse(audit["strict_reduction"])
        self.assertEqual(audit["reduction_J"], 0.)
        for name, sign in (("static", -1), ("moving", 1)):
            values = []
            for h, x in zip(result["cases"][name]["history"], audit["shared_error_J"]):
                gains = np.array(h["shoe_out_per_input"])
                r = np.array(h["source_radius_J"])
                np.testing.assert_array_equal(abs(np.array(x)), r)
                self.assertEqual(sum(x), 0.)
                # Opposite extrema attained by the same deposits.
                self.assertGreater(sign*(gains @ x), 0.)
                values.append(gains @ x)
            self.assertAlmostEqual(sign*sum(values), result["cases"][name]["allocation_radius_J"],
                                   delta=1e-20)

    def test_unequal_weights_and_rounding(self):
        def case(row, r=(1., 2., 3.)):
            return dict(history=[dict(shoe_out_per_input=row, source_radius_J=r)])

        u, v = [4., 3., 1.], [5., 1., 2.]
        audit = shared_support(case(u), case(v))
        self.assertTrue(audit["strict_reduction"])
        vertices = [(a, b, -a-b) for a, b in product([-1, 1], [-2, 2])]
        self.assertEqual(audit["shared_J"], max(np.subtract(v, u) @ x for x in vertices))
        self.assertIsNone(shared_support(case(u), case(v, [0., 0., 0.])))
        # Float supports coincide although the exact reduction is positive.
        audit = shared_support(case([1., 0., 0.]), case([1e20, 0., 0.]))
        self.assertEqual(audit["shared_J"], audit["independent_J"])
        self.assertTrue(audit["strict_reduction"])
        self.assertEqual(audit["reduction_J"], 2.)
