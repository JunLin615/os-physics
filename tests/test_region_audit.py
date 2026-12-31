import unittest

from os_physics import examples, import_contact, remesh
from os_physics._region_audit import audit


class Regions(unittest.TestCase):
    def test_relabel_equal_volumes(self):
        mesh = dict(nodes_m=[[0,0,0],[1,0,0],[0,1,0],[0,0,1],[0,0,-1]],
                    tetrahedra=[[0,1,2,3],[0,2,1,4]], cell_regions=["a","b"])
        cases = {k: dict(materials=dict(a={}, b={})) for k in ("reference", "rebuilt")}
        rows = audit(dict(reference=mesh, rebuilt=dict(mesh, cell_regions=["b","a"])), cases, 1e-10)
        self.assertEqual(rows["a"]["common_m3"], 0)
        self.assertFalse(rows["b"]["within"])

    def test_gravity(self):
        case = examples.load("analysis/remesh")
        for side in ("reference", "rebuilt"):
            case[side]["gravity_m_s2"] = [0, 0, -10]
        row = remesh.solve(**case)["regions"]["glass"]
        self.assertTrue(row["within"])
        self.assertAlmostEqual(row["reference"]["weight_N"][2], -25000e-6/6)
        case["rebuilt"]["materials"]["glass"]["rho_kg_m3"] *= 2
        self.assertFalse(remesh.solve(**case)["solved"])

    def test_body_force(self):
        case = examples.load("workflow/bench_cycle")["inputs"]["design"]["inputs"]["assembly"]
        case["thermal"]["times_s"] = [0, 1]
        case["stages"] = [dict(volume_loads=[dict(body="cold", region="pad",
                                                 force_N_m3=[0,0,1e5], power_W_m3=5e5)])]
        result = import_contact.solve(**case)
        self.assertAlmostEqual(result["result"]["history"][0]["input_J"], 0.5)
        self.assertAlmostEqual(sum(r["foundation_force_N"][2] for r in result["reactions"][0].values()),
                               2*2700e-6*9.81-.1)
        self.assertAlmostEqual(result["case"]["metadata"]["volume_loads"]["0"][0]["power_W"], .5)
