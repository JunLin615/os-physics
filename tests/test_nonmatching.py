import unittest
import numpy as np
from benchmarks.nonmatching import contact
from os_physics import solve


class Nonmatching(unittest.TestCase):
    def test_coupled(self):
        for left, right in [(1,2), (2,3), (3,2)]:
            case = contact(left,right)
            out = solve(case)
            step = out["history"][0]
            summary = step["resultants"][0]
            self.assertAlmostEqual(out["overlap"]["0"]["area_m2"], 1e-4)
            self.assertAlmostEqual(summary["closed_m2"], 1e-4)
            np.testing.assert_allclose(step["pressure_Pa"], 1e5, rtol=1e-10)
            np.testing.assert_allclose(summary["moment_Nm"], [0,-.05,.05], atol=1e-12)
            np.testing.assert_allclose(summary["normal_moment_error_Nm"], 0, atol=1e-12)
            self.assertAlmostEqual(sum(step["heat_out_W"]), 1.)
            self.assertAlmostEqual(step["balance_W"], 0.)
            split = 2*(left+1)**2
            reactions = np.asarray(step["structure"]["reaction_N"])
            np.testing.assert_allclose(reactions[:split].sum(axis=0), [10,0,0], atol=1e-9)
            np.testing.assert_allclose(reactions[split:].sum(axis=0), [-10,0,0], atol=1e-9)

    def test_reject_partial(self):
        case = contact()
        case["patches"][0]["other"].pop()
        with self.assertRaisesRegex(ValueError, "coverage"):
            solve(case)

    def test_slip_then_unload(self):
        case = contact(1,2)
        loads = np.zeros_like(case["structure"]["nodes_m"])
        for face in case["patches"][0]["faces"]:
            loads[face,1] += 50/6
        case["steps"] += [dict(loads_N=loads.tolist()), {}]
        cold, loaded, unloaded = solve(case)["history"]
        self.assertEqual(set(cold["state"]), {"stick"})
        self.assertEqual(set(loaded["state"]), {"open", "slip"})
        np.testing.assert_allclose(np.linalg.norm(loaded["shear_Pa"], axis=1),
                                   .3*np.array(loaded["pressure_Pa"]), atol=1e-8)
        self.assertAlmostEqual(loaded["balance_W"], 0.)
        reactions = np.array(loaded["structure"]["reaction_N"])
        np.testing.assert_allclose(reactions.sum(axis=0), [0,-50,0], atol=1e-7)
        self.assertGreater(unloaded["resultants"][0]["force_N"][1], 0.)

    def test_offset(self):
        from benchmarks.offset_contact import offset
        case = offset()
        out = solve(case)
        report = out["overlap"]["0"]
        step = out["history"][0]
        transfer = step["resultants"][0]["transfer"]
        for side, sign in [("a", -1), ("b", 1)]:
            self.assertAlmostEqual(report[f"uncovered_{side}_m2"], 4e-5)
            np.testing.assert_allclose(transfer[side]["force_N"], [18*sign, 0, 0], atol=1e-13)
            np.testing.assert_allclose(transfer[side]["moment_Nm"], [0, .09*sign, -.126*sign], atol=1e-13)
            reaction = np.array(step["structure"]["reaction_N"])[report[side]["nodes"]]
            np.testing.assert_allclose(transfer[side]["loads_N"], -reaction, atol=1e-13)
        self.assertAlmostEqual(sum(step["heat_out_W"]), 5.4)
        case["patches"][0]["overlap_m2"] = .0001
        with self.assertRaisesRegex(ValueError, "overlap_m2"):
            solve(case)

    def test_offset_slip_balance(self):
        from benchmarks.offset_contact import offset
        case = offset()
        model = case["structure"]
        model["fixed"] = [3*i+j for i, p in enumerate(model["nodes_m"])
                          if p[0] != .01 for j in range(3)]
        loads = np.zeros_like(model["nodes_m"])
        loads[1, 1] = 40
        case["steps"].append(dict(loads_N=loads.tolist()))
        step = solve(case)["history"][-1]
        transfer = step["resultants"][0]["transfer"]
        self.assertIn("slip", step["state"])
        np.testing.assert_allclose(transfer["balance_N"], 0, atol=1e-12)
        np.testing.assert_allclose(transfer["balance_Nm"], 0, atol=1e-14)
        x = np.array(model["nodes_m"])
        for side, region in [("a", slice(8)), ("b", slice(8, None))]:
            external = (np.array(step["structure"]["reaction_N"])+loads)[region]
            np.testing.assert_allclose(transfer[side]["force_N"], -external.sum(axis=0), atol=1e-8)
            np.testing.assert_allclose(transfer[side]["moment_Nm"],
                                       -np.cross(x[region], external).sum(axis=0), atol=1e-10)
