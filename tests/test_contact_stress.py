import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve


def bracket():
    return json.loads((Path(__file__).resolve().parents[1]/"examples/contact_stress.json").read_text())


class ContactStress(unittest.TestCase):
    def test_seating_pull_open(self):
        case = bracket()
        original = json.dumps(case)
        seated, sliding, opened = solve(case)["history"]
        self.assertEqual([s["contacts"][0]["state"] for s in (seated, sliding, opened)],
                         ["stick", "slip", "open"])
        self.assertEqual(json.dumps(case), original)
        # 1 N normal, 2 N pull opposed by 0.5 N friction.
        np.testing.assert_allclose(sliding["local_end_N_Nm"][0], [-1.5, -1, -1, 1.5, 1, 0], atol=1e-12)
        np.testing.assert_allclose(sliding["axial_stress_Pa"], [1500])
        section = sliding["sections"][0]
        np.testing.assert_allclose(section["x_m"], [0, .5, 1])
        np.testing.assert_allclose(section["normal_Pa"], [[121500, -118500], [61500, -58500], [1500]*2])
        self.assertAlmostEqual(seated["sections"][0]["max_Pa"], 120000)
        self.assertAlmostEqual(opened["sections"][0]["min_Pa"], -240000)

    def test_support_motion_and_thermal_strain(self):
        case = bracket()
        case["anchors"]["tip"]["fixed_axes"] = [0, 1, 2]
        case["elements"][0].update(alpha_per_K=1e-5, delta_K=1, pretension_N=4)
        case.update(load_steps=[{}, {}], support_steps_m_rad=[{}, {"tip": [1e-5, 0, 0]}])
        cold_length, expanded = solve(case)["history"]
        # Held thermal strain subtracts 16 N from installed tension.
        for step, expected in ((cold_length, -12), (expanded, 4)):
            np.testing.assert_allclose(step["sections"][0]["axial_N"], expected)
            np.testing.assert_allclose(step["sections"][0]["normal_Pa"], expected/.001)

    def test_optional_and_invalid(self):
        case = bracket()
        element = case["elements"][0]
        del element["fibre_y_m"]
        with self.assertRaisesRegex(ValueError, "stations"):
            solve(case)
        del element["stations"]
        self.assertNotIn("sections", solve(case)["history"][0])
        out = solve(dict(case, member_forces=True))["history"][1]
        self.assertEqual(out["sections"], [None])
        np.testing.assert_allclose(out["axial_stress_Pa"], [1500])
        with self.assertRaisesRegex(ValueError, "boolean"):
            solve(dict(case, member_forces=1))
