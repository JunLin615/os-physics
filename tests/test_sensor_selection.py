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
