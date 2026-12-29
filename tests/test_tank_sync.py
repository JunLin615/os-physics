import unittest

from benchmarks.tank_windows import study, witness


class Synchronization(unittest.TestCase):
    def test_minimum_shift(self):
        # A positive excursion in the first second can be hidden by
        # shifting the complete record late. Remaining zero readings
        # limit the usable offset correction to one residual radius.
        for amplitude in (.32, .832, 1.):
            values = [amplitude, 0., 0., 0.]
            for bias in (0., .04, .1):
                required = 1-(.08+min(.08, bias))/amplitude
                result = witness(values, 1., bias, .08, 0.)
                self.assertAlmostEqual(result["required_s"], required)
                self.assertIsNone(witness(values, required-1e-6, bias, .08, 0.))

    def test_no_gaps(self):
        result = study(gap_s=0.)
        self.assertFalse(result["unresolved"])
        self.assertAlmostEqual(result["first_possible_s"], .49631879872)
        self.assertEqual([r["index"] for r in result["missed"]], [0,1])
        self.assertAlmostEqual(result["missed"][0]["required_s"], 1-.16/.832)
