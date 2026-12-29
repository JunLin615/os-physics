from unittest import TestCase
import numpy as np

from benchmarks.stop_feedback import pulse
from os_physics import solve


class StopFeedback(TestCase):
    def test_pulse(self):
        result = solve(pulse())
        fields = result["fields"]
        old = 0.
        # Right half capacity 1 J/K. Eliminate force from the end-temperature
        # equation and solve the resulting scalar quadratic on the closed branch.
        c = 1/5e8+.36/3.5e8
        for row,left,snapshot in zip(fields["intervals"],[10,10,0],fields["snapshots"]):
            a,b = .12e-6/c,(.12e-6*left-1.6e-6)/c
            rhs = old/20+.05*left
            rise = rhs/.11
            if a*rise+b>0:
                rise = max(np.roots([4e-4*a,.11+4e-4*b,-rhs]))
            load = max(0.,a*rise+b)
            bath = row["stop_feedback"]
            self.assertAlmostEqual(bath["mean_temperature_K"],300+rise)
            self.assertAlmostEqual(bath["compression_N"],load)
            self.assertAlmostEqual(bath["heat_J"],20*(.01+4e-4*load)*rise)
            self.assertAlmostEqual(row["sink_J"],sum(row["thermostat_J"])+bath["heat_J"])
            self.assertLess(abs(row["imbalance_J"]),1e-9)
            self.assertAlmostEqual(snapshot["structure"]["stop_resultants"][0]["normal_force_N"],-load)
            old = rise
        self.assertEqual(solve(result["case"])["history_K"],fields["history_K"])

    def test_constant(self):
        model = pulse()
        model["thermal"].pop("isothermal_groups")
        spec = model["thermal"]["stop_feedback"]
        spec.update(bath_K=[300,301,299],slope_W_m2K_N=0)
        coupled = solve(model)["fields"]
        del model["thermal"]["stop_feedback"]
        model["thermal"]["thermal_baths"] = dict(right=dict(h_W_m2K=100,bath_K=spec["bath_K"]))
        normal = solve(model)["fields"]
        np.testing.assert_allclose(coupled["history_K"],normal["history_K"],atol=1e-10,rtol=0)
        for a,b in zip(coupled["intervals"],normal["intervals"]):
            self.assertAlmostEqual(a["stop_feedback"]["heat_J"],b["bath_J"][0])

    def test_bracket(self):
        model = pulse()
        model["thermal"]["stop_feedback"]["bracket_N"] = [0,1]
        with self.assertRaisesRegex(ValueError,"interval 0"):
            solve(model)
