import unittest

import numpy as np

from os_physics import import_contact, posts


class SeatPulse(unittest.TestCase):
    def test_driven(self):
        a = posts.example(.001)["assembly"]
        a["vibration"] = dict(stage=9, count=5, transient=dict(
            times_s=[0., 2e-6, 4e-6], mass_per_s=200,
            heat=dict(friction_heat_to_faces=[.3]),
            base_m_s2=[[0,0,0], [0,0,100], [0,0,0]]))
        data = import_contact.solve(**a)
        v = data["vibration"]
        self.assertGreater(v["frequency_Hz"][0], 0)
        rows = v["transient"]
        self.assertEqual(rows[0]["joints"], data["result"]["history"][9]["structure"]["joints"])
        self.assertNotEqual(rows[0]["joints"][0]["force_on_a_N"],
                            rows[-1]["joints"][0]["force_on_a_N"])
        # Isolate the upper instrument and its bolt. Only the seats
        # transfer energy to the two cooled posts.
        cap = np.array(data["result"]["capacity_J_K"][:16])
        for start, end in zip(rows, rows[1:]):
            dt = end["time_s"]-start["time_s"]
            stored = cap @ (np.array(end["temperature_K"][:16])-start["temperature_K"][:16])
            out = sum(j["heat_a_to_b_W"] for j in end["joints"])*dt
            self.assertAlmostEqual(stored+out, end["heat"]["input_J"], places=12)
