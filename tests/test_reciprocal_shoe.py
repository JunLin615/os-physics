import unittest

import numpy as np
from scipy.optimize import brentq

from benchmarks.reciprocal_shoe import coupled
from os_physics import solve


class StressHeat(unittest.TestCase):
    def test_isothermal_fixed_strain(self):
        case = solve(coupled(1, 1, 0))["case"]
        case["isothermal_groups"] = [list(range(len(case["initial_K"])))]
        case["stop_feedback"].update(slope_W_m2K_Pa=0., background_W_m2K=4000.)
        # 2 J/K at constant stress. V E alpha^2 = 56 microjoules/K².
        def residual(t):
            return 2*(t-310)-28e-6*(t*t-310**2)+.4*(t-300)
        expected = brentq(residual, 300., 310.)
        fields = solve(case)
        np.testing.assert_allclose(fields["temperature_K"], expected, rtol=0, atol=1e-9)
        row = fields["intervals"][0]
        self.assertAlmostEqual(row["stop_feedback"]["reversible_J"], 28e-6*(310**2-expected**2))
        self.assertLess(abs(row["imbalance_J"]), 1e-10)

    def test_free_balance(self):
        fields = solve(coupled(2, 2, 0))["fields"]
        for row in fields["intervals"]:
            q = row["stop_feedback"]
            self.assertGreater(q["reversible_J"], 0.)
            self.assertLess(q["heat_trace_W"][-1], 1e-10)
            self.assertAlmostEqual(row["stored_J"]+q["reversible_J"]+row["sink_J"], 0., places=9)

    def test_limits(self):
        data = coupled(1, 1, 0)
        data["thermal"]["stop_feedback"]["max_iterations"] = 2
        with self.assertRaisesRegex(RuntimeError, "heat mismatch"):
            solve(data)
        data["thermal"]["capacity_J_m3K"]["metal"] = 8000.
        with self.assertRaisesRegex(ValueError, "constant-strain"):
            solve(data)
        data["order"] = 2
        with self.assertRaisesRegex(ValueError, "P1"):
            solve(data)

    def test_prescribed_temperature_history(self):
        data = coupled(1, 1, 0)
        data["thermal"]["fixed_K"] = dict(cold=[310., 305.], warm=[310., 305.])
        row = solve(data)["fields"]["intervals"][0]
        q = row["stop_feedback"]
        expected = 28e-6*(310**2-305**2)
        self.assertAlmostEqual(q["reversible_J"], expected)
        self.assertAlmostEqual(sum(row["thermostat_J"])+q["heat_J"], 10.-expected)
