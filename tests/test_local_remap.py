from copy import deepcopy
import unittest

import numpy as np

from os_physics import bench, remesh
from os_physics._remap import project


class Local(unittest.TestCase):
    def test_coarsen(self):
        nodes = [[0,0,0],[1,0,0],[0,1,0],[0,0,1]]
        old = dict(nodes_m=nodes+[[.5,0,0]], tetrahedra=[[0,4,2,3],[4,1,2,3]],
                   cell_regions=["pad"]*2)
        new = dict(nodes_m=nodes, tetrahedra=[[0,1,2,3]], cell_regions=["pad"])
        r = project(old, new, [300]*4+[312], {"pad": 2}, 300, 1e-10)
        self.assertAlmostEqual(r["before_J"], 1)
        self.assertAlmostEqual(r["after_J"], 1)
        np.testing.assert_allclose(r["initial_K"], 303)

    def test_cycle(self):
        case = bench.example(False)["assembly"]
        case["thermal"]["initial_K"]["hot"] = list(range(300,308))
        case["thermal"]["times_s"] = [0,1,3]
        case["stages"] = case["stages"][:2]
        new = deepcopy(case)
        mesh = new["bodies"]["hot"]["mesh"]
        mesh["text"] = mesh["text"].replace("1 0 0 0\n2 10 0 0", "2 10 0 0\n1 0 0 0")
        self.assertFalse(remesh.solve(case, new)["within"])
        row = remesh.solve(case, new, transfer="initial")
        np.testing.assert_allclose(row["transfer"]["hot"]["initial_K"], [301,300,*range(302,308)])
        result = remesh.solve(case, new, transfer="continue", solve_fields=True)
        old, rebuilt = [result["fields"][key]["result"] for key in ("reference","rebuilt")]
        self.assertAlmostEqual(result["transfer"]["hot"]["difference_J"], 0.)
        np.testing.assert_allclose(rebuilt["contact_transfer"]["distance_m"], 0, atol=1e-12)
        before = old["history"][-1]["resultants"][0]["cumulative_slip_work_J"]
        after = rebuilt["history"][0]["resultants"][0]
        self.assertAlmostEqual(after["cumulative_slip_work_J"], before+after["slip_work_J"])
