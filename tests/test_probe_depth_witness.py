import unittest

from benchmarks.probe_depth_witness import study, value
from benchmarks.probe_lag_transfer import transfer


class VerifiedLimits(unittest.TestCase):
    def test_nominal_independent_projection(self):
        ref = transfer(dict(leaves=[]), 64, .75, 128, 32)
        both = [value(1/64, .75, t, 128, 32) for t in (.0025, .0045)]
        central, radius = [.75*a+.25*b for a, b in zip(*both)]
        self.assertAlmostEqual(central, sum(ref["nominal_K"])/2, places=12)
        self.assertAlmostEqual(radius, ref["series_tail_K"], places=12)

    def test_unknown_and_low_resolution(self):
        self.assertIn("unresolved", study(levels=0))
        result = study(axial=64, transverse=16)
        self.assertFalse(result["opposite"])
        self.assertEqual([row["sign"] for row in result["trials"]], [0, 0])
        for row in result["trials"]:
            self.assertEqual(len(row["calibration"]["runs"]), 2)
