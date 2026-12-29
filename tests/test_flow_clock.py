import unittest
from copy import deepcopy

import numpy as np
from scipy.integrate import quad

from benchmarks.flow_clock import case
from benchmarks.fluid_audit import study
from os_physics.calorimetry import solve


class FlowClock(unittest.TestCase):
    def test_exact(self):
        data = case()
        original = deepcopy(data)
        result = solve(**data)["fluid_study"]
        self.assertEqual(data,original)
        self.assertEqual(result["direction"]["positive_probability"],[0,1,.5])
        for row in result["samples"]:
            dt = row["clocks"]["feeds"]["cold supply"]["rate"]["offset_s"]
            delay = row["clocks"]["outlet"]["offset_s"]
            # Invert the two clocks directly. H in J/g relative to 300 K.
            def h(x):
                return x+.005*x*x

            def power(t):
                cold = 1+t-dt
                warm = 3-t
                shift = .1*(t-1)
                out = 10.455+.1*(t-1-delay)/1.0002
                return (cold+warm)*h(out)-cold*h(shift)-warm*h(20+shift)

            q = np.array([quad(power,i,i+1)[0] for i in range(2)])
            np.testing.assert_allclose(row["coolant_J"],q,rtol=0,atol=1e-11)
            np.testing.assert_allclose(row["gains"],4/(4-dt))
            np.testing.assert_allclose(row["adjusted_coolant_J"],q*4/(4-dt))
            np.testing.assert_allclose(row["in_minus_out_kg"],-.001*dt,atol=1e-16)

    def test_single(self):
        c = study(8,4)
        c.pop("model")
        c.pop("aggregate_model")
        c["times_s"] = [.1,1,1.9]
        clocks = dict(outlet=dict(offset_s=.01),rate=dict(drift_ppm=1500),inlet={})
        c["fluid_study"].update(samples=[dict(probability=1.,fluid=c["fluid"],clocks=clocks)])
        expected = solve(**c)["fluid_study"]["coolant"]["mean_J"]
        c.pop("fluid_study")
        c["clock_study"] = dict(source="same",samples=[dict(probability=1.,clocks=clocks)])
        np.testing.assert_allclose(expected,solve(**c)["clock_study"]["mean_J"])

    def test_singular_sample(self):
        data = case("rate")
        cold = data["feeds"]["cold supply"]["rate"]
        # A shifted linear segment makes both feeds identical over the window.
        cold["csv_text"] = "s,v\n-2,3\n0,1\n2,3\n2.1,3.1"
        data["feeds"]["warm supply"]["rate"]["csv_text"] = "s,v\n0,3\n2,1"
        rows = data["fluid_study"]["samples"]
        rows[0]["clocks"]["feeds"]["cold supply"]["rate"]["offset_s"] = 0
        rows[1]["clocks"]["feeds"]["cold supply"]["rate"]["offset_s"] = 2
        report = solve(**data)["fluid_study"]
        self.assertEqual(report["samples"][1]["fit_status"],"rank_deficient")
        self.assertEqual(report["adjustment_status"],"incomplete_fits")
        self.assertNotIn("adjusted_direction",report)

    def test_invalid(self):
        data = case()
        row = data["fluid_study"]["samples"][1]
        for clocks in [dict(outlet_rate=dict(offset_s=.2)),dict(feeds={"wrong":{}}),
                       dict(feeds={"warm supply":dict(inlet=dict(drift_ppm=-1e6))}),
                       dict(rate={})]:
            row["clocks"] = clocks
            with self.assertRaisesRegex(ValueError,"fluid sample 1"):
                solve(**data)
