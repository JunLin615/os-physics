import unittest

import numpy as np

from benchmarks.fixture_perturbation import compare, study, transient


class PulseWidth(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.source = study("P1", trilinear=True, depth=0, include_temperature=True)
        cls.energy = np.zeros_like(cls.source["thermal_delta_K"])
        cls.energy[[20, 21]] = [-1.e-7, 1.e-7]

    def test_same_power_up_to_switch(self):
        settings = dict(density=2700., heat_space_order=4)
        short = compare(self.source, self.energy/2, 2, 3.e-6, **settings)
        long = compare(self.source, self.energy, 2, 3.e-6, pulse_steps=2, **settings)
        self.assertEqual(short["history"][0], long["history"][0])
        early, late = long["history"]
        self.assertNotEqual(short["history"][1], late)
        self.assertLess(late["closure_K"], 1.e-15)
        np.testing.assert_allclose(np.subtract(late["fixed_path_K"], short["history"][1]["fixed_path_K"]),
                                   early["fixed_path_K"], atol=1.e-9, rtol=0.)

    def test_bad_width(self):
        for count in (0, 3, True, 1.5):
            with self.assertRaisesRegex(ValueError, "pulse duration"):
                transient(self.source, 2, first_pulse_J=self.energy, pulse_steps=count)
