import unittest
from copy import deepcopy

from os_physics import examples, instrument


class InstrumentHeat(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.job = examples.load("analysis/instrument_heat")["instrument"]
        cls.fields = examples.solve("analysis/instrument_heat")
        cls.obs = cls.fields["observations"]["optic"]
        cls.audit = cls.fields["case"]["metadata"]["instrument"]

    def test_closed_balance(self):
        audit = self.audit
        self.assertAlmostEqual(audit["registration"]["area_m2"], 1e-4)
        self.assertEqual(audit["registration"]["nodes"], [0, 2, 4, 6])
        self.assertLessEqual(audit["residuals_W"][-1], self.job["tolerance_W"])
        self.assertGreater(audit["residuals_W"][1], self.job["tolerance_W"])
        self.assertAlmostEqual(audit["applied_J"], .75)
        for stage in audit["stages"]:
            self.assertEqual(stage["missed"], [2])
            self.assertAlmostEqual(stage["reflected_W"], .75)
            self.assertAlmostEqual(stage["balance_error_W"], 0)
            self.assertAlmostEqual(stage["return_heat"]["mapped_W"], .25)
            self.assertGreater(stage["hits"][0]["point_m"][0], 0.)
            self.assertLess(stage["hits"][0]["reflected_direction"][0], -.99)
        # Adiabatic bodies, 2 W for one second then 1 W for two seconds plus light.
        history = self.fields["result"]["history"]
        self.assertAlmostEqual(sum(r["stored_J"] for r in history), 4.75)
        self.assertEqual(history[-1]["input_W"], 0.)

    def test_wrong_pick_and_partial_area(self):
        pick = self.job["pick"]
        packet = deepcopy(self.job["packet"])
        with self.assertRaisesRegex(ValueError, "successful Mech pick"):
            instrument.register(packet, dict(pick, observation_id="other"), self.obs)
        # Keep every vertex on the P1 surface but remove half the aperture.
        item = packet["instances"][0]
        item["triangle_faces"][1] = 1
        with self.assertRaisesRegex(ValueError, "incomplete coverage"):
            instrument.register(packet, pick, self.obs)

    def test_miss_and_ray_units(self):
        beam = dict(origins_m=[[-1., 2., 3.]], directions=[[1., 0., 0.]], power_W=[2.], absorptance=.5)
        record = instrument.trace(self.obs, 0, **beam)
        self.assertEqual(record["missed_W"], 2.)
        self.assertEqual(record["return_heat"]["nodal_power_W"], [0.]*4)
        with self.assertRaisesRegex(ValueError, "unit rays"):
            instrument.trace(self.obs, 0, **dict(beam, directions=[[2., 0., 0.]]))
