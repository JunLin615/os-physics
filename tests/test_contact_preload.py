import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve


def clamp():
    return json.loads((Path(__file__).resolve().parents[1]/"examples/contact_preload.json").read_text())


class ContactPreload(unittest.TestCase):
    def test_reclamp_after_slip(self):
        case = clamp()
        original = json.dumps(case)
        history = solve(case)["history"]
        self.assertEqual(original, json.dumps(case))
        states = [step["contacts"][0] for step in history]
        self.assertEqual([c["state"] for c in states], ["stick", "stick", "slip", "stick", "stick", "open"])
        self.assertEqual([c["preload_N"] for c in states], case["contacts"][0]["preload_steps_N"])
        np.testing.assert_allclose([c["normal_N"] for c in states], [2, 2, .5, 2, 2, 0])
        np.testing.assert_allclose([c["tangent_N"] for c in states], [0, -.5, -.25, -.25, .25, 0])
        np.testing.assert_allclose([step["displacement_m_rad"][1][0] for step in history],
                                   np.array([0, .5, .75, .75, .25, 0])*1e-6, atol=1e-15)

    def test_constant_and_staged_opposing_contacts(self):
        case = clamp()
        lower = case["contacts"][0]
        del lower["preload_steps_N"]
        lower.update(preload_N=10., gap_m=0.)
        case["contacts"].append(dict(node="tip", normal=[0, -1], kn_N_m=9000, kt_N_m=1e6,
                                     mu=.5, gap_m=.002, preload_steps_N=[0, 28, 0]))
        case.update(load_steps=[{}, {}, {}], support_steps_m_rad=[{}, {"root": [0, .001, 0]}, {}])
        history = solve(case)["history"]
        # Both contacts engage in step 1. 1 N from support motion
        # is shared by two 9 kN/m stops and the 1 kN/m beam.
        y = 1/19000
        np.testing.assert_allclose([s["displacement_m_rad"][1][1] for s in history], [.001, y, .001])
        np.testing.assert_allclose([c["normal_N"] for c in history[1]["contacts"]], [10-9000*y, 10+9000*y])
        self.assertNotIn("preload_N", history[1]["contacts"][0])

    def test_bad_schedule(self):
        for extra in (dict(preload_steps_N=[1]*5), dict(preload_N=1), dict(preload_steps_N=[-1]*6),
                      dict(preload_steps_N=[None]*6)):
            case = clamp()
            case["contacts"][0].update(extra)
            with self.assertRaisesRegex(ValueError, "preload_steps_N"):
                solve(case)
