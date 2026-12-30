import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve
from os_physics.axial_bank_cycle import _capacity
from os_physics.axial_bank import Crosshead


class Capacity(unittest.TestCase):
    def test_example(self):
        case = json.loads((Path(__file__).resolve().parents[1]/"examples"/"axial_bank_cycle.json").read_text())
        out = solve(dict(case,cells=3,rtol=1e-6,branch_ceiling_K=321))
        check = out["branch_check"]
        self.assertTrue(check["sufficient"])
        self.assertAlmostEqual(check["temperature_cap_K"][0],320.14609617)
        for row in out["history"]:
            self.assertTrue(np.all(np.max(row["temperature_K"],axis=1)<=check["temperature_cap_K"]))
            self.assertTrue(np.all(np.array(row["compression_N"])<=check["force_cap_N"]))
        with self.assertRaises(ValueError):
            solve(dict(case,branch_ceiling_K=False))

    def test_single_spring_limit(self):
        # No free overlap. A high derivative can still defeat contraction.
        def check(beta,ceiling):
            return _capacity(np.array([2.]),np.array([20.]),1.,np.array([beta]),
                             300,np.array([310.]),ceiling)
        self.assertTrue(check(.001,311)["sufficient"])
        self.assertFalse(check(.002,311)["sufficient"])
        self.assertFalse(check(.001,309)["maps_inside"])

    def test_unequal_rods(self):
        head = Crosshead([-.5,.1,.3],[1.,3.,6.],2.,1.)
        gap = np.array([.1,.02,.3])
        upper = np.array([302.,305.,300.])
        beta = np.array([.0001,.0002,.00005])
        report = _capacity(head.k,gap,.01,beta,300,upper,306.)
        self.assertTrue(report["sufficient"])
        for saved in (upper,upper[::-1]*.98):
            f = np.zeros(3)
            for _ in range(12):
                f = head.balance(.01*(saved*np.exp(beta*f)-300)-gap)
                self.assertTrue(np.all(f<=report["force_cap_N"]))
