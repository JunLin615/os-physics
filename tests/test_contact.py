import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve


def example():
    return json.loads((Path(__file__).resolve().parents[1] / "examples/contact.json").read_text())


class ContactTests(unittest.TestCase):
    def test_coulomb_cycle(self):
        history = solve(example())["history"]
        rows = [step["contacts"][0] for step in history]
        self.assertEqual([c["state"] for c in rows],
                         ["stick", "stick", "slip", "stick", "slip", "open"])
        # ky=1000 N/m, kn=9000 N/m share the installed 10 N preload.
        np.testing.assert_allclose([c["normal_N"] for c in rows], [1, 1, 1, 1, 1, 0])
        np.testing.assert_allclose([c["tangent_N"] for c in rows], [0, -.4, -.5, -.1, .5, 0])
        # After sliding the anchor moves to 1 um. On unloading to 1.2 N,
        # (kx+kt)*x = 1.2 N + kt*1 um.
        self.assertAlmostEqual(history[3]["displacement_m_rad"][1][0], 1.1e-6, delta=1e-14)
        self.assertAlmostEqual(rows[-1]["anchor_m"], -1e-6, delta=1e-14)

    def test_clearance_and_frictionless_limit(self):
        case = example()
        case["contacts"][0].update(gap_m=0.001, preload_N=0, mu=0)
        case["load_steps"] = [[[0, 0, 0], [1, fy, 0]] for fy in (-0.5, -2)]
        a, b = solve(case)["history"]
        self.assertEqual(a["contacts"][0]["state"], "open")
        self.assertAlmostEqual(b["contacts"][0]["normal_N"], .9)
        np.testing.assert_allclose(b["displacement_m_rad"][1][:2], [1e-6, -.0011])

    def test_two_flexible_bodies(self):
        case = example()
        case["nodes_m"] += [[0, 0], [1, 0]]
        case["elements"].append(dict(case["elements"][0], nodes=[2, 3]))
        case["fixed"] += [6, 7, 8]
        case["contacts"][0]["other"] = 3
        case["load_steps"] = [[[0, 0, 0]] * 4]
        out = solve(case)["history"][0]
        self.assertAlmostEqual(out["contacts"][0]["normal_N"], 10 / 19)
        np.testing.assert_allclose(np.sum(out["reaction_N_Nm"], axis=0), 0, atol=1e-12)

    def test_diagnostics(self):
        with self.assertRaisesRegex(RuntimeError, "step 2"):
            solve(dict(example(), max_iterations=1))
        for args in (dict(mu=-.1), dict(normal=[1, 1]), dict(other=1), dict(kn_N_m=0)):
            case = example()
            case["contacts"][0].update(args)
            with self.assertRaises(ValueError):
                solve(case)
