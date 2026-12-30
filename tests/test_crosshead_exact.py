from fractions import Fraction as Q
from itertools import product
import json
from pathlib import Path
import unittest

from os_physics import solve
from os_physics.axial_bank import Crosshead
from os_physics._crosshead_exact import _balance


class Audit(unittest.TestCase):
    def test_bad_proposals(self):
        # Independent equilibrium from forces, spring deflections and moments.
        head = Crosshead([-2, 0, 1, 3], [4, 3, 1, 5], 2, 7)
        for values in product(range(-1, 2), repeat=4):
            free = list(map(Q, values))
            (force, slack, u, angle), _ = _balance(head, free, [0]*4)
            self.assertEqual(2*u, sum(force))
            self.assertEqual(7*angle, sum(x*f for x, f in zip([-2, 0, 1, 3], force)))
            for x, k, f, d, t in zip([-2, 0, 1, 3], [4, 3, 1, 5], force, slack, free):
                self.assertEqual(d, u+x*angle+f/k-t)
                self.assertEqual(min(d, f), 0)

    def test_near_tie(self):
        # Equal offsets. Force 1 on first spring moves the head by 1.
        for e, expected in ((0., "touch"), (-2.**-53, "open"), (2.**-52, "loaded")):
            r = solve(dict(kind="axial_bank", source="synthetic", offset_m=[0, 0],
                           local_N_m=[1, 1], free_overlap_m=[2, 1+e],
                           support_N_m=1, torsion_Nm_rad=1, audit_balance=True))
            audit = r["frozen_balance"]
            self.assertEqual(audit["state"], ["loaded", expected])
            if e > 0:
                self.assertEqual(audit["compression_N"][1], float(2*Q(e)/3))

    def test_saved_slack(self):
        data = json.loads((Path(__file__).parents[1]/"examples/axial_bank_cycle.json").read_text())
        result = solve(dict(data, audit_balance=True))
        for i, row in enumerate(result["history"]):
            audit = row["frozen_balance"]
            if i == 2:
                self.assertEqual(audit["state"][0], "loaded")
                self.assertEqual(audit["clearance_m"][0], 0.)
            for j, slack in enumerate(row["signed_slack_m"]):
                terms = [audit[k][j] for k in ("clearance_m", "force_contribution_m",
                                                "assembly_contribution_m", "evaluation_contribution_m")]
                self.assertAlmostEqual(sum(terms), slack, delta=1e-21)
        with self.assertRaises(ValueError):
            solve(dict(data, audit_balance=1))
