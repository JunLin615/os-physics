import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve


def beam(motions):
    path = Path(__file__).resolve().parents[1] / "examples/contact.json"
    case = json.loads(path.read_text())
    del case["fixed"]
    case["anchors"] = dict(root=dict(point_m=[0, 0], tolerance_m=1e-8, fixed_axes=[0, 1, 2]))
    return dict(case, load_steps=[{} for _ in motions], support_steps_m_rad=motions)


class MovingSupport(unittest.TestCase):
    def test_driven_slide_then_unload(self):
        case = beam([{}, {"root": [2e-6, 0, 0]}, {"root": [1.2e-6, 0, 0]}, {}])
        history = solve(case)["history"]
        rows = [s["contacts"][0] for s in history]
        # EA/L = kt = 1 MN/m. At 2 um the tip trails the base by T/(EA/L).
        np.testing.assert_allclose([row["tangent_N"] for row in rows], [0, -.5, -.1, .5])
        np.testing.assert_allclose([s["displacement_m_rad"][1][0] for s in history],
                                   [0, 1.5e-6, 1.1e-6, .5e-6], atol=1e-15)
        np.testing.assert_allclose([s["reaction_N_Nm"][0][0] for s in history], [0, .5, .1, -.5])
        self.assertEqual(history[-1]["displacement_m_rad"][0][0], 0)

    def test_rotation_and_absolute_motion(self):
        case = beam([[[0, 1e-3, 1e-3], [0, 0, 0]], {"root": [0, 0, .5e-3]}])
        first, last = solve(case)["history"]
        self.assertEqual(first["contacts"][0]["state"], "open")
        np.testing.assert_allclose(first["displacement_m_rad"][1], [0, .002, .001], atol=1e-14)
        # Tip motion = root rotation times 1 m + N/(3EI/L^3).
        expected = (10-9000*.0005)/10
        self.assertAlmostEqual(last["contacts"][0]["normal_N"], expected)
        np.testing.assert_allclose(last["reaction_N_Nm"][0], [0, -expected, -expected], atol=1e-12)

    def test_common_motion_of_paired_nodes(self):
        case = beam([[[0, 0, 0]]*4, [[2e-6, -3e-6, 0]]*4])
        del case["anchors"]
        case["nodes_m"] *= 2
        case["elements"].append(dict(case["elements"][0], nodes=[2, 3]))
        case["fixed"] = list(range(12))
        case["contacts"][0]["other"] = 3
        first, last = solve(case)["history"]
        self.assertEqual(first["contacts"], last["contacts"])
        np.testing.assert_allclose(last["reaction_N_Nm"][1::2], [[0, -10, 0], [0, 10, 0]], atol=1e-12)

    def test_invalid(self):
        for motion in ({"absent": [0, 0, 0]}, [[0, 0, 0], [0, 0, 1e-20]],
                       {"root": [0, 0, np.nan]}, [[0, 0, 0]]):
            with self.assertRaises(ValueError):
                solve(beam([motion]))
        case = beam([{"root": [0, 0, 0], "alias": [0, 0, 0]}])
        case["anchors"]["alias"] = case["anchors"]["root"]
        with self.assertRaisesRegex(ValueError, "once"):
            solve(case)
        with self.assertRaisesRegex(ValueError, "one support"):
            solve(dict(beam([{}]), support_steps_m_rad=[]))
