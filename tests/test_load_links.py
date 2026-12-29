import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve


class LoadLinks(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/sliding_coupled.json").read_text())
        self.case.update(contact_W_K=[0], contact_W_KN=[1])

    def test_inclined_pad(self):
        # N rises from 0 to 2, falls from 2 to 2/3 during 4/9 of
        # the middle stroke, stays there, then drops linearly to zero.
        rows = solve(self.case)["history"]
        np.testing.assert_allclose([sum(link[2] for link in row["contact_links"]) for row in rows],
                                   [1., 4/9*4/3+5/9*2/3, 1/3])

    def test_ramp_over_node(self):
        self.case.update(shear_per_closure=None, friction=0, a_m=[[0], [1]], times_s=[0,1],
                         closure_m=[[-.001],[.001]], b_m=[[0,.75,1]]*2)
        # Integral of max(2t-1,0) times each piecewise linear track shape.
        links = solve(self.case)["history"][0]["contact_links"]
        np.testing.assert_allclose(links, [[0,1,1/144],[0,2,5/36],[0,3,5/48]])

    def test_constant_load(self):
        self.case.update(shear_per_closure=None, normal_N=[2], closure_m=None,
                         normal_stiffness_N_m=None)
        for drive in (None, [1000]):
            case = dict(self.case,drive_N_m=drive)
            baseline = solve(dict(case, contact_W_K=[2], contact_W_KN=None))
            loaded = solve(case)
            for a,b in zip(loaded["history"],baseline["history"]):
                np.testing.assert_allclose(a["contact_links"], b["contact_links"])

    def test_passive_replay(self):
        case = json.loads((Path(__file__).parents[1]/"examples/sliding_passive.json").read_text())
        case.update(contact_W_K=[0,0], contact_W_KN=[.001,.002])
        fb = solve(case)["thermal_feedback"]
        self.assertEqual(fb["status"], "converged")
        for i,row in enumerate(fb["replay"]["history"]):
            n = 1e6*np.maximum(0, fb["closure_m"][i:i+2]).mean(axis=0)
            expected = n*row["contact_fraction"]*case["contact_W_KN"]
            for pad in [0,1]:
                self.assertAlmostEqual(sum(g for j,_,g in row["contact_links"] if j==pad), expected[pad])

    def test_slope(self):
        for invalid in ([-1], [], [1,2]):
            with self.assertRaisesRegex(ValueError, "contact_W_KN"):
                solve(dict(self.case, contact_W_KN=invalid))
