import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve


def example(kind):
    path = Path(__file__).resolve().parents[1] / "examples" / f"{kind}_anchors.json"
    return json.loads(path.read_text())


class SupportTests(unittest.TestCase):
    def test_harmonic(self):
        r = solve(example("dynamic"))

        def phasor(key, unit, node):
            real = np.array(r[f"{key}_real_{unit}"])
            imag = np.array(r[f"{key}_imag_{unit}"])
            return (real + 1j*imag)[:, node, 0]

        w = np.array([0, 10])
        factor = 1 + .01j*w
        u = -1.5/(2000*factor - w**2)
        spring = -1000*factor*u
        np.testing.assert_allclose(phasor("relative", "m_rad", 1), u)
        np.testing.assert_allclose(phasor("spring", "N_Nm", 1), spring)
        # Full bar mass 3 kg, translational inertia from the two row sums.
        np.testing.assert_allclose(phasor("reaction", "N_Nm", 0) + spring,
                                   3 - 1.5*w**2*u)
        np.testing.assert_allclose(phasor("reaction", "N_Nm", 1), 0, atol=1e-12)

    def test_transient(self):
        case = example("dynamic")
        del case["frequency_Hz"]
        case.update(time_s=[0, .001, .002])
        r = solve(case)
        spring = np.array(r["spring_N_Nm"])[:, 1, 0]
        clamp = np.array(r["reaction_N_Nm"])[:, 0, 0]
        tip = np.array(r["absolute_accel_m_rad_s2"])[:, 1, 0]
        np.testing.assert_allclose(clamp + spring, 1.5*(1 + tip))

    def test_contact_load_history(self):
        case = example("contact")
        case["nodes_m"].reverse()
        r = solve(case)
        self.assertEqual(r["anchors"]["tip"]["node"], 0)
        closed, opened = r["history"]
        for step, dy in [(closed, -1/11000), (opened, 1/2000)]:
            self.assertAlmostEqual(step["displacement_m_rad"][0][1], dy)
            self.assertAlmostEqual(step["spring_N_Nm"][0][1], -1000*dy)
            self.assertAlmostEqual(step["reaction_N_Nm"][1][1], -1000*dy)
            self.assertAlmostEqual(step["contacts"][0]["normal_N"], max(0, -9000*dy))
        case["load_steps"] = [{"misspelled": [0, 2, 0]}]
        with self.assertRaisesRegex(ValueError, "unknown contact anchor"):
            solve(case)

    def test_detached(self):
        for kind in ("dynamic", "contact"):
            case = example(kind)
            case["nodes_m"][1][0] = 1.01
            with self.assertRaisesRegex(ValueError, "tip matches 0"):
                solve(case)
