import json
from pathlib import Path
from unittest import TestCase
import numpy as np
from os_physics import solve


class Parts(TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/parts.json").read_text())

    def test_series(self):
        for n in (1,2):
            for p in self.case["parts"].values():
                p["shape"] = [n,n,n]
            self.case["order"] = n
            out = solve(self.case)
            self.assertAlmostEqual(out["anchors"]["probe"]["mean_displacement_m"][0],1.5e-6,places=13)
            np.testing.assert_allclose(np.array(out["fields"]["stress_Pa"])[:,0],1e5)
            self.assertEqual(out["max_snap_m"],0)
            self.assertEqual(solve(out["case"])["displacement_m"],out["fields"]["displacement_m"])

    def test_wrong_part(self):
        self.case["anchors"]["probe"]["part"] = "base"
        with self.assertRaisesRegex(ValueError,"matches 0"):
            solve(self.case)

    def test_bad_bond(self):
        self.case["parts"]["base"]["shape"] = [1,2,1]
        with self.assertRaisesRegex(ValueError,"nonconforming"):
            solve(self.case)
        self.case["parts"]["tip"]["origin_m"][0] = .009
        with self.assertRaisesRegex(ValueError,"overlap"):
            solve(self.case)


class ThermalParts(TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/thermal_parts.json").read_text())

    def test_remesh(self):
        for n in (1, 2, 3):
            for spec in self.case["parts"].values():
                spec["shape"] = [n, n, n]
            result = solve(self.case)
            anchors = result["anchors"]
            self.assertAlmostEqual(anchors["heater"]["area_m2"], 1e-4)
            self.assertEqual(len(anchors["heater"]["triangles"]), 2*n*n)
            self.assertAlmostEqual(anchors["junction"]["mean_temperature_K"], 310)
            self.assertAlmostEqual(anchors["heater"]["mean_temperature_K"], 330)
            self.assertAlmostEqual(result["fields"]["balance_W"], 0)
            self.assertEqual(solve(result["case"])["temperature_K"], result["fields"]["temperature_K"])

    def test_exchange(self):
        thermal = self.case["thermal"]
        thermal["thermal_baths"] = {"heater":dict(h_W_m2K=50, bath_K=300)}
        thermal["radiation"] = {"heater":dict(emissivity=.8, surroundings_K=300)}
        out = solve(self.case)
        t = out["anchors"]["heater"]["mean_temperature_K"]
        self.assertAlmostEqual((t-300)/30 + 1e-4*(50*(t-300)+.8*5.670374419e-8*(t**4-300**4)), 1)

    def test_conflicts(self):
        self.case["anchors"]["edge"] = dict(part="base", face="y-")
        self.case["thermal"]["fixed_K"]["edge"] = 310
        with self.assertRaisesRegex(ValueError, "conflicting"):
            solve(self.case)

    def test_mistarget(self):
        for changes, message in [(dict(observe="junction"), "exterior face"),
                                 (dict(illuminated="missing"), "unknown thermal"),
                                 (dict(conductivity_W_mK={"A":1}), "named materials")]:
            with self.subTest(changes=changes), self.assertRaisesRegex(ValueError, message):
                solve(dict(self.case, thermal=dict(self.case["thermal"], **changes)))
        self.case["parts"]["tip"]["size_m"][0] = .011
        with self.assertRaises(ValueError):
            solve(self.case)

    def test_moved_support(self):
        self.case["parts"]["base"].update(origin_m=[-.001, 0, 0], size_m=[.011, .01, .01])
        with self.assertRaisesRegex(ValueError, "support differs from expected_bounds_m"):
            solve(self.case)

    def test_named_pulse(self):
        from benchmarks.named_pulse import coupon, reference
        fine = reference(80)
        np.testing.assert_allclose(reference(40), fine, rtol=0, atol=.002)
        errors = []
        for n in (1, 2):
            model = coupon(n, 8)
            result = solve(model)
            fields = result["fields"]
            self.assertEqual(result["case"]["capacity_J_m3K"], [1e6, 2e6])
            self.assertAlmostEqual(sum(fields["capacity_J_K"]), 3.)
            self.assertAlmostEqual(sum(row["input_J"] for row in fields["intervals"]), 10.)
            sensor = fields["thermometers"]["offset"]
            self.assertEqual(sensor, solve(result["case"])["thermometers"]["offset"])
            self.assertAlmostEqual(sensor["area_m2"], .006*.007/2)
            errors.append(abs(np.array(sensor["history_K"])[[8, 16]]-fine))
        self.assertTrue(np.all(errors[1] < .4*errors[0]))

    def test_named_pulse_inputs(self):
        from benchmarks.named_pulse import coupon
        for changes, expected in [(dict(initial_K=[300]), "uniform"),
                                  (dict(times_s=None), "times_s"),
                                  (dict(capacity_J_m3K={"A":1}), "named materials")]:
            model = coupon(1, 2)
            model["thermal"].update(changes)
            with self.subTest(changes=changes), self.assertRaisesRegex(ValueError, expected):
                solve(model)

    def test_initial_field(self):
        from benchmarks.named_pulse import coupon
        for n in (1, 3):
            model = coupon(n, 2)
            model["thermal"]["initial_K"] = dict(
                frame="bench", axes_m=dict(z=[0, .01], x=[0, .006, .02]),
                values_K=[[300, 300], [303, 306], [310, 320]])
            result = solve(model)
            x, _, z = np.array(result["case"]["structure"]["nodes_m"]).T
            initial = 300+500*x*(1+100*z)
            np.testing.assert_allclose(result["fields"]["history_K"][0], initial, atol=1e-12, rtol=0)
            self.assertEqual(solve(result["case"])["history_K"], result["fields"]["history_K"])

    def test_invalid_initial_field(self):
        from benchmarks.named_pulse import coupon
        for change, message in [(dict(frame="lab"), "frame"), (dict(values_K=[300]), "values_K"),
                                (dict(axes_m=dict(x=[0, .019])), "coverage"),
                                (dict(axes_m=dict(x=[0, 0])), "increasing"),
                                (dict(values_K=[301, 310]), "fixed_K")]:
            model = coupon(1, 2)
            spec = dict(frame="bench", axes_m=dict(x=[0, .02]), values_K=[300, 310])
            model["thermal"]["initial_K"] = dict(spec, **change)
            with self.subTest(change=change), self.assertRaisesRegex(ValueError, message):
                solve(model)
