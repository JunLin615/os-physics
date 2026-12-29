import unittest
from math import exp
import numpy as np
from benchmarks.elastic_heat import compare, heated, reference


class ElasticHeat(unittest.TestCase):
    def test_constant_slip(self):
        # Already at yield, sliding 4 um in one second gives constant 8 uW.
        _, _, work, rim, rise, backward = reference(np.array([[6e-6, 0], [10e-6, 0]]), .25)
        np.testing.assert_allclose([work, rim, rise, backward],
                                   [8e-6, 28e-6, 10e-6*(1-exp(-1)), 5e-6], atol=1e-16)

    def test_fixed_vertices(self):
        a, b = heated(1), heated(4)
        self.assertEqual(a["steps"], b["steps"][::4])
        self.assertEqual(a["thermal"]["times_s"][1:], b["thermal"]["times_s"][1::4])
        with self.assertRaisesRegex(ValueError, "positive"):
            heated(0)

    def test_ledger(self):
        coarse, fine = compare(1, .25), compare(4, .25)
        for row in (coarse, fine):
            total = row["center_J"]+row["rim_J"]
            self.assertAlmostEqual(row["deposited_J"], .25*total, places=14)
            self.assertAlmostEqual(row["external_J"], .75*total, places=14)
            self.assertAlmostEqual(row["stored_J"], .2*row["rise_K"], places=12)
            self.assertAlmostEqual(row["stored_J"]+row["rejected_J"], .25*total, places=12)
            self.assertAlmostEqual(row["rise_K"]-row["reference_rise_K"],
                                   row["time_bias_K"]+row["slip_bias_K"], places=14)
            self.assertLess(row["center_J"], row["exact_center_J"])
        for name in ("exact_center_J", "exact_rim_J", "reference_rise_K"):
            self.assertAlmostEqual(coarse[name], fine[name], places=14)
        for name in ("max_anchor_error_m", "max_displacement_error_m", "time_bias_K", "slip_bias_K"):
            self.assertLess(abs(fine[name]), abs(coarse[name]))
