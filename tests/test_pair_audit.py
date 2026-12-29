import unittest
import numpy as np
from benchmarks.elastic_heat import heated
from benchmarks.nonmatching import contact
from os_physics import solve


class PairAudit(unittest.TestCase):
    def test_rigid_reseat(self):
        case = heated(1)
        case["structure"]["fixed"] = list(range(18))
        case["steps"] = [dict(support_m=[[x*1e-6, 0., z*1e-6]]) for x, z in
                         [(4, 0), (9, -2), (0, 0), (8, 0)]]
        case["thermal"]["times_s"] = list(range(5))
        old = solve(case)
        out = solve(dict(case, pair_limit_m=[7e-6]))
        flags = [s.pop("pair_first_exceeded") for s in out["history"]]
        for row, expected in zip(flags, (-1, 1, 1, 1)):
            self.assertEqual(set(row), {expected})
        for step, x in zip(out["history"], (4, 9, 0, 8)):
            offset = np.array(step.pop("pair_offset_m"))
            np.testing.assert_allclose(offset[:, 0], -x*1e-6)
            np.testing.assert_allclose(offset[:, 1:], 0.)
            total = step["resultants"][0]
            audit = total.pop("pair_audit")
            self.assertEqual(audit["exceeded"], x != 4)
            self.assertAlmostEqual(audit["flagged_closed_m2"], 2e-4 if x in (0, 8) else 0.)
            self.assertAlmostEqual(audit["cumulative_flagged_slip_work_J"],
                                   total["cumulative_slip_work_J"]-6e-6, places=14)
        self.assertEqual(out, old)

    def test_free_node(self):
        case = heated(1)
        first = solve(dict(case, pair_limit_m=[4e-6]))["history"][0]
        audit = first["resultants"][0]["pair_audit"]
        self.assertAlmostEqual(audit["flagged_m2"], 4e-4/3)
        self.assertAlmostEqual(audit["cumulative_flagged_slip_work_J"], 12e-6)
        np.testing.assert_allclose(np.array(first["pair_offset_m"])[::3, 0], -3e-6)

    def test_nonmatching(self):
        case = contact(1, 2)
        loads = np.zeros_like(case["structure"]["nodes_m"])
        for face in case["patches"][0]["faces"]:
            loads[face, 1] += 50/6
        case["steps"].append(dict(loads_N=loads.tolist()))
        cold, loaded = solve(dict(case, pair_limit_m=[1e-6]))["history"]
        self.assertFalse(cold["resultants"][0]["pair_audit"]["exceeded"])
        self.assertTrue(loaded["resultants"][0]["pair_audit"]["exceeded"])
        offset = np.array(loaded["pair_offset_m"])
        np.testing.assert_allclose(offset[:, 0], 0., atol=1e-16)
        # For this flat patch the solved spring equals anchor minus offset.
        np.testing.assert_allclose(offset, np.array(loaded["anchor_m"]) -
                                   np.array(loaded["shear_Pa"])/1e10, atol=1e-16)

    def test_limits(self):
        for invalid in ([], [True], [-1], [0], [1, 1]):
            with self.assertRaisesRegex(ValueError, "pair_limit_m"):
                solve(dict(heated(1), pair_limit_m=invalid))
