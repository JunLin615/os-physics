import unittest

import numpy as np

from benchmarks.rail_exchange import model
from os_physics import solve




class Conductance(unittest.TestCase):
    def test_clipped(self):
        data = model()
        a, b, c = solve(data)["history"]
        # Full pressure adds .1 W/K. Half triangular ramps contribute
        # .025 W/K centered at 1/6 and 5/6 respectively.
        for row, average, center in [(a, .1, .5), (b, .025, 1/6), (c, .025, 5/6)]:
            self.assertAlmostEqual(sum(row["earlier_W_K"]), .005+average*(1-center))
            self.assertAlmostEqual(sum(row["later_W_K"]), .005+average*center)
            self.assertAlmostEqual(sum(row["conductance_W_K"]), .01+average)
            self.assertLess(abs(row["imbalance_J"]), 1.e-12)
        self.assertAlmostEqual(sum(b["endpoint_conductance_W_K"]), .01)
        self.assertAlmostEqual(sum(c["endpoint_conductance_W_K"]), .11)
        self.assertGreater(sum(b["heat_out_W"]), 0.)

    def test_constant_temperature(self):
        data = model()
        data["thermal"]["fixed_K"] = {str(i): 300. for i in range(8)}
        a, b, c = solve(data)["history"]
        np.testing.assert_allclose([sum(row["heat_out_W"]) for row in (a, b, c)], [.22, .07, .07])
        data["rail"]["heat_rule"] = "endpoint"
        a, b, c = solve(data)["history"]
        np.testing.assert_allclose([sum(row["heat_out_W"]) for row in (a, b, c)], [.22, .02, .22])

    def test_guard(self):
        data = model()
        with self.assertRaisesRegex(ValueError, "heat_rule"):
            solve(dict(data, slip_rule="endpoint"))
        data["rail"]["heat_rule"] = "unknown"
        with self.assertRaisesRegex(ValueError, "heat_rule"):
            solve(data)


class ContinuousTime(unittest.TestCase):
    def test_reference(self):
        from benchmarks.rail_exchange import reference
        a, b = reference(), reference("Radau")
        for key in ("exchanged_J", "min_final_K", "rail_stored_J"):
            self.assertAlmostEqual(a[key], b[key], places=9)
        for row in (a, b):
            self.assertAlmostEqual(row["rail_stored_J"], .75*(.0075045+.0059955), places=13)
            self.assertLess(abs(row["imbalance_J"]), 1.e-12)

    def test_opposite_time_bias(self):
        from benchmarks.rail_exchange import reference, compare
        target = reference()
        for rule, sign in [("affine", 1), ("endpoint", -1)]:
            coarse, fine = (compare(n, rule) for n in (2, 4))
            for key in ("exchanged_J", "min_final_K"):
                error = sign*(fine[key]-target[key])
                self.assertGreater(error, 0.)
                self.assertLess(error, sign*(coarse[key]-target[key]))
