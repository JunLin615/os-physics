import unittest

import numpy as np

from os_physics import examples, workflow


class Stack(unittest.TestCase):
    def setUp(self):
        self.job = examples.load("workflow/stack_scan")
        self.track = self.job["inputs"]["assembly"]["retrace"]

    def test_characteristic_matrix(self):
        mount = workflow.solve(**self.job)["steps"]["mount"]["fields"]
        meta = mount["case"]["metadata"]
        for row in meta["retrace"]["projections"]:
            energy = 0
            for hit in row["hits"]:
                stack = hit["stack"]
                angle = np.radians(stack["angle_deg"])
                self.assertNotEqual(angle, np.arccos(.8))
                self.assertAlmostEqual(stack["layers"][1]["n"][1],
                                       .18+.002*(hit["temperature_K"]-300))
                # Propagate tangential E and H backwards from the exit.
                q0 = np.cos(angle)
                qs = np.sqrt(1.52**2-np.sin(angle)**2)
                E, H = 1, qs
                for film in reversed(stack["layers"]):
                    q = np.sqrt(complex(*film["n"])**2-np.sin(angle)**2)
                    phase = 2*np.pi*q*film["thickness_nm"]/532
                    c, s = np.cos(phase), -1j*np.sin(phase)
                    E, H = c*E+s*H/q, s*q*E+c*H
                power = stack["incident_W"]
                R = abs((q0*E-H)/(q0*E+H))**2
                T = qs/q0*abs(2*q0/(q0*E+H))**2
                self.assertAlmostEqual(stack["reflected_W"], power*R, places=13)
                self.assertAlmostEqual(stack["transmitted_W"], power*T, places=13)
                energy += (1-R-T)*power*(row["stage"]+1)
            state = mount["result"]["history"][row["stage"]]
            self.assertAlmostEqual(energy, state["stored_J"], places=10)

    def test_conflict(self):
        self.track["absorption"] = {"scan": {}}
        with self.assertRaisesRegex(ValueError, "one absorption"):
            workflow.solve(**self.job)

    def test_range(self):
        self.track["stacks"]["scan"]["range_K"] = [290, 300]
        with self.assertRaisesRegex(ValueError, "temperature range"):
            workflow.solve(**self.job)
