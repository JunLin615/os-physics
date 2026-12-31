import unittest

from os_physics import examples
from os_physics.project import record, replay, run


class Selection(unittest.TestCase):
    def setUp(self):
        self.channel = dict(path="temperature_K/0", sigma=1.,
                            calibration=dict(span=dict(gain=.5, offset=1., pivot=306)))
        self.case = dict(source="synthetic resistor", model=examples.load("thermal"),
                         parameters={"power_W/0": "W"}, readings={"temperature_K/0": "K"},
                         samples=[dict(probability=.5, values={"power_W/0": p}) for p in (4., 8.)],
                         selection=dict(target="temperature_K/0", channels={"a": self.channel}, count=1))

    def test_one_sensor(self):
        row = run(self.case, "ensemble")["selection"]["ranked"][0]
        # T = 304 or 308. Calibration errors are 0 and 2 K per sigma.
        # True variance 4, noise 1, mean conditional calibration variance 2.
        self.assertAlmostEqual(row["weights"][0], 4/7)
        self.assertAlmostEqual(row["rms"]**2, 12/7)
        self.assertAlmostEqual(row["calibration_rms"]["span"]**2, 2*(4/7)**2)
        data = record(self.case, source="synthetic", revision="test", analysis="ensemble",
                      readings={"selection/ranked/0/rms": dict(unit="K", absolute=1e-10)})
        self.assertTrue(replay(data)["within"])

    def test_shared_error(self):
        self.case["selection"].update(channels=dict(a=self.channel, b=self.channel), count=2)
        row = run(self.case, "ensemble")["selection"]["ranked"][0]
        # Averaging halves only the independent variance.
        self.assertAlmostEqual(row["rms"]**2, 4*2.5/6.5)

    def test_invalid_calibration(self):
        self.channel["calibration"]["span"].pop("pivot")
        with self.assertRaisesRegex(ValueError, "pivot"):
            run(self.case, "ensemble")

    def test_contact_workflow(self):
        data = examples.solve("workflow/sensor_selection")["steps"]["choose"]["fields"]["selection"]
        self.assertEqual(len(data["ranked"]), 3)
        self.assertEqual(data["ranked"][-1]["channels"], ["cold", "hot"])
        self.assertAlmostEqual(data["ranked"][0]["rms"]*1e9, 78.56, delta=.1)
        for row in data["ranked"]:
            self.assertAlmostEqual((row["rms"]/data["prior_std"])**2,
                                   sum((r/data["prior_std"])**2 for r in
                                       [row["physical_rms"], row["noise_rms"],
                                        *row["calibration_rms"].values()]))

    def test_condition(self):
        self.case["selection"]["observed"] = {"a": 304}
        self.case["comparison"] = dict(model=self.case["model"], criteria={
            "temperature_K/0": dict(target=304, limit=2, tie=0)})
        fields = run(self.case, "ensemble")
        result = fields["selection"]["conditioning"]
        # Second state's measurement variance is 1 + 2².
        import math
        w = 1/(1+math.exp(-8/5)/math.sqrt(5))
        self.assertAlmostEqual(result["probabilities"][0], w)
        self.assertAlmostEqual(result["mean"][0], 4*w+8*(1-w))
        effect = fields["comparison"]["effects"][0]
        self.assertAlmostEqual(effect["exceed_b"], .5)
        self.assertAlmostEqual(effect["conditional"]["exceed_b"], 1-w)

    def test_no_data(self):
        self.case["selection"]["observed"] = {"a": None}
        fields = run(self.case, "ensemble")
        result = fields["selection"]["conditioning"]
        self.assertEqual(result["missing"], ["a"])
        self.assertEqual(result["covariance"], fields["covariance"])

    def test_censor_given_shared_calibration(self):
        import math
        self.case["selection"].update(channels=dict(a=self.channel, b=self.channel),
                                      observed=dict(a=dict(below=306), b=304))
        result = run(self.case, "ensemble")["selection"]["conditioning"]
        # State two has covariance [[5,4],[4,5]]. Given b=304, a has
        # mean 308-16/5 and variance 5-16/5.
        p = .5*math.erfc(-2/math.sqrt(2))
        q = .5*math.erfc(-1.2/math.sqrt(2*1.8))
        self.assertAlmostEqual(result["censored"]["log_probability"][1], math.log(q))
        self.assertAlmostEqual(result["probabilities"][0], p/(p+q*math.exp(-8/5)/math.sqrt(5)))
        self.assertAlmostEqual(result["squared_mahalanobis"][1], 16/5)
        self.assertEqual(result["used"], ["a", "b"])

    def test_tail_and_invalid_censor(self):
        spec = self.case["selection"]
        spec.update(observed=dict(a=dict(above=500)))
        result = run(self.case, "ensemble")["selection"]["conditioning"]
        self.assertLess(result["censored"]["log_probability"][1], -1000)
        self.assertAlmostEqual(result["probabilities"][1], 1.)
        spec["channels"]["b"] = self.channel
        for invalid in [dict(a=dict(below=305, above=304)),
                        dict(a=dict(above=304), b=dict(under=306)), dict(a=dict(above=True))]:
            spec["observed"] = invalid
            with self.assertRaises(ValueError):
                run(self.case, "ensemble")

    def test_exposure_decision(self):
        import math
        fields = examples.solve("workflow/sensor_censor")["steps"]["choose"]["fields"]
        effect = fields["comparison"]["effects"][0]
        self.assertEqual([r[-2] for r in fields["samples"]], [2e-8, 1e-8, 1e-8, 1e-8])
        tail = .5*math.erfc(2.5/math.sqrt(2))
        self.assertEqual(effect["exceed_a"], .75)
        self.assertAlmostEqual(effect["conditional"]["exceed_a"], 3*tail/(1+2*tail))
        self.assertEqual(effect["conditional"]["exceed_b"], 0.)

    def test_joint_thresholds_given_exact_report(self):
        import math
        self.case["selection"].update(channels=dict(a=self.channel, b=self.channel, c=self.channel),
                                      observed=dict(a=dict(above=308), b=308, c=dict(below=308)))
        result = run(self.case, "ensemble")["selection"]["conditioning"]
        # At state two, after observing b, covariance is 4/5, variance 9/5.
        p = .25-math.asin(4/9)/(2*math.pi)
        self.assertAlmostEqual(result["censored"]["log_probability"][1], math.log(p), places=9)
        self.assertEqual(result["squared_mahalanobis"], [16., 0.])
        self.assertEqual([e["channel"] for e in result["censored"]["events"]], ["a", "c"])

    def test_three_thresholds(self):
        import math
        self.case["selection"].update(channels=dict(a=self.channel, b=self.channel, c=self.channel),
                                      observed={k: dict(above=308) for k in "abc"})
        result = run(self.case, "ensemble")["selection"]["conditioning"]["censored"]
        # Trivariate normal orthant formula. The first draw has zero shared error.
        self.assertAlmostEqual(result["log_probability"][0], 3*math.log(.5*math.erfc(4/math.sqrt(2))))
        p = .125+3*math.asin(.8)/(4*math.pi)
        self.assertAlmostEqual(math.exp(result["log_probability"][1]), p, delta=3e-5)
        self.assertEqual(result["log_change"][0], 0.)

    def test_detection_replicate(self):
        import math
        self.case["selection"].update(observed={"a": dict(below=304)},
                                      detection={"a": dict(above=304)})
        self.case["comparison"] = dict(model=self.case["model"], criteria={
            "temperature_K/0": dict(target=304, limit=0, tie=0)})
        fields = run(self.case, "ensemble")
        # Independent new calibration. The second state has variance 5.
        miss = .5*math.erfc(4/math.sqrt(10))
        detection = fields["selection"]["detection"]
        self.assertAlmostEqual(detection["success"], (.5+1-miss)/2)
        self.assertAlmostEqual(detection["conditional_success"], (.25+miss*(1-miss))/(.5+miss))
        effect = fields["comparison"]["effects"][0]
        self.assertAlmostEqual(effect["detected_within_a"], .25)
        self.assertAlmostEqual(effect["conditional"]["detected_within_b"], .25/(.5+miss))
        self.assertEqual(detection, fields["comparison"]["detection"])

    def test_detection_only(self):
        spec = self.case["selection"]
        spec.update(detection={"a": dict(above=308)})
        self.assertNotIn("conditional_success", run(self.case, "ensemble")["selection"]["detection"])
        for gates in [{}, {"a": None}, {"a": 304}, {"z": dict(below=300)}]:
            spec.update(detection=gates)
            with self.assertRaises(ValueError):
                run(self.case, "ensemble")

    def test_two_plane_detection(self):
        fields = examples.solve("workflow/sensor_detection")["steps"]["choose"]["fields"]
        self.assertAlmostEqual(fields["selection"]["detection"]["success"], .064843, places=6)
        self.assertAlmostEqual(fields["comparison"]["detection"]["success"], .999968, places=6)
        effect = fields["comparison"]["effects"][0]
        self.assertAlmostEqual(effect["detected_within_a"], .004063, places=6)
        self.assertAlmostEqual(effect["conditional"]["detected_within_a"], .000420, places=6)
        self.assertAlmostEqual(effect["detected_within_b"], fields["comparison"]["detection"]["success"])

    def test_persistent_calibration(self):
        import math
        spec = self.case["selection"]
        spec.update(observed={"a": dict(above=308)}, detection={"a": dict(above=308)},
                    persistent=["span"])
        self.case["comparison"] = dict(model=self.case["model"], criteria={
            "temperature_K/0": dict(target=308, limit=0, tie=0)})
        fields = run(self.case, "ensemble")
        d = fields["comparison"]["detection"]
        # Second state's new and old reports share variance 4 out of 5.
        repeat = .5+math.asin(.8)/math.pi
        self.assertAlmostEqual(math.exp(d["conditional_log_probability"][1]), repeat)
        self.assertEqual(d["conditional_log_probability"][0], d["log_probability"][0])
        w = fields["selection"]["conditioning"]["probabilities"][1]
        self.assertAlmostEqual(fields["comparison"]["effects"][0]["conditional"]["detected_within_b"],
                               repeat*w)
        spec.update(observed={"a": 309})
        d = run(self.case, "ensemble")["selection"]["detection"]
        self.assertAlmostEqual(math.exp(d["conditional_log_probability"][1]),
                               .5*math.erfc(-.8/math.sqrt(2*1.8)))

        # B moves the bath down 4 K. Its second state is now at 304 K
        # with zero calibration effect despite A's common gain.
        other = examples.load("thermal")
        other["fixed_K"]["2"] = 296
        self.case["comparison"]["model"] = other
        d = run(self.case, "ensemble")["comparison"]["detection"]
        self.assertAlmostEqual(math.exp(d["conditional_log_probability"][1]),
                               .5*math.erfc(4/math.sqrt(2)))

    def test_persistent_requires_sources(self):
        spec = self.case["selection"]
        spec.update(observed={"a": 308}, detection={"a": dict(above=308)})
        for keys in [["other"], ["span", "span"], "span", []]:
            spec["persistent"] = keys
            with self.assertRaisesRegex(ValueError, "persistent"):
                run(self.case, "ensemble")

    def test_round_correlation(self):
        import math
        spec = self.case["selection"]
        spec.update(rounds=[{"a": {"above": 308}}, {}, {"a": {"above": 308}}],
                    correlation={"span": -.5}, detection={"a": {"above": 308}})
        r = run(self.case, "ensemble")["selection"]
        c = r["conditioning"]
        # In state 2 the signal equals threshold. Calibration contributes
        # 4/5 of variance. Use exact two- and three-dimensional orthants.
        pair = .25+math.asin(.8*.25)/(2*math.pi)
        triple = .125+sum(math.asin(.8*(-.5)**k) for k in (1, 2, 3))/(4*math.pi)
        self.assertAlmostEqual(math.exp(c["censored"]["log_probability"][1]), pair, places=8)
        self.assertAlmostEqual(math.exp(r["detection"]["conditional_log_probability"][1]),
                               triple/pair, delta=2e-5)
        self.assertEqual(c["missing"], [[1, "a"]])

    def test_round_numeric_holdout(self):
        import math
        spec = self.case["selection"]
        spec.update(rounds=[{"a": 309}], correlation={"span": .5},
                    detection={"a": {"above": 308}})
        r = run(self.case, "ensemble")["selection"]
        # Conditional mean shift 2/5 and variance 5-4/5.
        self.assertAlmostEqual(math.exp(r["detection"]["conditional_log_probability"][1]),
                               .5*math.erfc(-.4/math.sqrt(2*4.2)))
        spec["correlation"]["span"] = 1.1
        with self.assertRaisesRegex(ValueError, "correlation"):
            run(self.case, "ensemble")
