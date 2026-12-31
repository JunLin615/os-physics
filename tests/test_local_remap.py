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

    def test_lumped_enthalpy(self):
        nodes = [[0,0,0],[1,0,0],[0,1,0],[0,0,1]]
        old = dict(nodes_m=nodes+[[.5,0,0]], tetrahedra=[[0,4,2,3],[4,1,2,3]],
                   cell_regions=["pad"]*2)
        new = dict(nodes_m=nodes, tetrahedra=[[0,1,2,3]], cell_regions=["pad"])
        law = dict(pad=dict(reference_K=300, slope_J_m3K2=.5, range_K=[299,320]))
        r = project(old, new, [300]*4+[312], {"pad": 2}, 300, 1e-10, law)
        # Hot vertex represents 1/24 m³ with 2*12 + 0.25*12² J/m³.
        self.assertAlmostEqual(r["before_J"], 2.5)
        self.assertAlmostEqual(r["after_J"], 2.5)
        np.testing.assert_allclose(r["initial_K"], 296+np.sqrt(76))

    def test_bearing_and_material(self):
        from os_physics import posts
        case = posts.example(.001)["assembly"]
        case["thermal"].update(times_s=[0,1,3], capacity_law=dict(
            pad=dict(reference_K=301, slope_J_m3K2=1e4, range_K=[280,320])))
        case["stages"] = case["stages"][:2]
        case["thermal"]["initial_K"]["hot"] = 305
        r = remesh.solve(case, deepcopy(case), transfer="initial")
        hot = r["transfer"]["hot"]
        self.assertAlmostEqual(hot["tie_before_J"], 1.)
        self.assertAlmostEqual(hot["after_J"], 1+5*.99+.005*25)
        r = remesh.solve(case, deepcopy(case), transfer="continue", solve_fields=True)
        h = r["fields"]["reference"]["result"]["history"]
        np.testing.assert_allclose(r["transfer"]["hot"]["initial_K"], h[-1]["temperature_K"][:8])
        for row in r["transfer"].values():
            self.assertAlmostEqual(row["before_J"], sum(row["assembled_J"])+row["tie_after_J"])

    def test_transport(self):
        from os_physics._remap import restore
        state = dict(frame="base", sample_m=[[0,0,0],[1,0,0]], patch_index=[0,0],
                     normal=[[0,0,1]]*2, anchor_m=[[1,0,0],[3,0,0]], cumulative_J=[4],
                     weight_m2=[.25,.75], pressure_Pa=[10,30], shear_Pa=[[2,0,0],[-6,0,0]])
        args = ("base", np.array([[.1,0,0],[.9,0,0],[1,0,0]]), np.zeros(3,int),
                np.array([[0,0,1]]*3))
        anchors, work, report = restore(state, *args, np.array([.5,.25,.25]))
        np.testing.assert_allclose(anchors[:,0], [2,3,3])
        np.testing.assert_allclose(report["pressure_Pa"], [20,30,30])
        self.assertEqual(work.tolist(), [4])
        for key in ("before_N","after_N"):
            np.testing.assert_allclose(report["pairs"][0][key], [-4,0,25])
        with self.assertRaisesRegex(ValueError, "equal pair area"):
            restore(state, *args, np.ones(3))

    def test_rebalanced(self):
        a = bench.example(False)["assembly"]
        a["thermal"]["times_s"] = [0,1,3]
        a["stages"] = a["stages"][:2]
        r = remesh.solve(a, deepcopy(a), transfer="transport", solve_fields=True)
        rebuilt = r["fields"]["rebuilt"]["result"]
        pair = rebuilt["contact_transfer"]["pairs"][0]
        np.testing.assert_allclose(pair["before_N"], pair["after_N"], atol=1e-12)
        expected = r["fields"]["reference"]["result"]["history"][-1]
        np.testing.assert_allclose(pair["after_N"], expected["resultants"][0]["force_N"], atol=1e-12)
        np.testing.assert_allclose(rebuilt["contact_transfer"]["anchor_m"], expected["anchor_m"])
