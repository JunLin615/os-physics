"""Generated cuts, independently registered partners and swept prisms."""
from copy import deepcopy
import unittest

from os_physics import project
from test_partition_multicore import twin


def switch(split=False):
    job = twin(split)
    mesh = job["reference"]
    for i in (6,15):
        mesh["nodes_m"][i][0] += .1
        mesh["nodes_m"][i+1][1] += .1
    # A second offset support is already present but joins the search
    # only after the first wear cut. Only the right half changes partners.
    mesh["nodes_m"] += [[x,y,z+.0002] for x,y,z in mesh["nodes_m"][14:18]]
    mesh["tetrahedra"].append([18,20,19,21])
    mesh["faces"].update(other=[[18,19,20]],edge=[[19,20,21]])
    mesh["cell_regions"].append("C")
    mesh["cell_bodies"].append("other")
    job["surfaces"].update(other=["other","C"],edge=["other","C"])
    job["fields"]["other"] = dict(C=dict(nodes=list(range(18,22)),
        temperature_K=[300]*4,displacement_m=[[0.]*3]*4))
    for s in job["edits"]:
        s["fill"]["other"] = deepcopy(s["fill"]["seat"])
    for s in job["edits"][1:]:
        s["radial_origins_m"]["top"] = dict(partition="remesh",max_travel_m=.01)
        a = s["advance"]
        a["surface_loads"]["fixed"].update(other="xyz",edge="xyz")
    f = job["edits"][2]["advance"]["follower"]
    f["skins"]["other"] = "other"
    f["pairs"].append(dict(f["pairs"][0],target="other"))
    return job


class CutRoutes(unittest.TestCase):
    def test_switch(self):
        rows = project.run(switch(),"partition_history")["history"]
        cut = rows[1]
        gauge = cut["gauges"]["top"]
        atlas = gauge["radial_atlas"]
        self.assertEqual(len(atlas["centers_m"]),2)
        self.assertEqual(atlas["unmatched_after"],[])
        self.assertLess(max(atlas["travel_bounds_m"]),.01)
        report = rows[2]["interval"]["contact_steps"][0]["skin_transfer"]["bar"]
        self.assertEqual(report["chart"]["origin_m"],atlas)
        routes = {r["new"][1]:r for r in report["routes"] if r["slip_J"]>1e-12}
        # Two 1/2 m² triangles, each under 100 Pa, mu=.2, slip=.0048 m.
        for name in ("seat","other"):
            r = routes[name]
            self.assertEqual(r["old"][1],"seat")
            self.assertAlmostEqual(r["slip_J"],.048,12)
            self.assertAlmostEqual(r["target_J"],.048*.7,12)
            self.assertAlmostEqual(r["source_J"],.048*.3,12)
            self.assertAlmostEqual(r["wear_m3"],.000048,12)
        self.assertAlmostEqual(routes["seat"]["carried_spring_J"],.001,12)
        self.assertAlmostEqual(routes["other"]["discarded_spring_J"],.001,12)
        self.assertEqual(routes["other"]["carried_spring_J"],0.)
        for row in rows[1:]:
            m = row["gauges"]["top"]["materials"]["A"]
            self.assertAlmostEqual(m["prism_m3"],row["retreat"]["cuts"]["bar"]["removed_m3"],12)
            self.assertLess(m["sum_abs_volume_difference_m3"],1e-12)

    def test_rejected_routes(self):
        job = switch()
        job["edits"][1]["radial_origins_m"]["top"]["max_travel_m"] = 1e-6
        rows = project.run(job,"partition_history")["history"]
        self.assertEqual(rows[1]["gauges"]["top"]["status"],"lost")
        report = rows[2]["interval"]["contact_steps"][0]["skin_transfer"]["bar"]
        self.assertAlmostEqual(report["wear"]["removed"]["slip_J"],.096,12)
        self.assertEqual(report["spring_after_J"],0.)

    def test_bore(self):
        from test_partition_remesh import bore,run
        m = run(bore())["materials"]["A"]
        self.assertAlmostEqual(m["prism_m3"],4*(4/3)*(1-.8**3),12)
        self.assertLess(m["sum_abs_volume_difference_m3"],1e-12)

    def test_mixed(self):
        import numpy as np
        from test_partition_auto import job,square
        from test_partition_remesh import run
        a = square([[0,1,2],[0,2,3]])
        b = square([[0,1,3],[1,2,3]])
        # The two exposed triangles have changed diagonals. One node
        # retreats and another advances, with all rays still in the fan.
        scales = np.array([.9,1.,1.15,1.])
        c = np.array(a["nodes_m"][4])
        b["nodes_m"][:4] = (c+scales[:,None]*(np.array(a["nodes_m"][:4])-c)).tolist()
        case = job(a,b)
        case["edits"][0]["radial_origins_m"]["top"] = dict(partition="remesh",
            max_travel_m=.3,before=["a","b"],centers_m=dict(a=c.tolist(),b=c.tolist()))
        m = run(case)["materials"]["A"]
        # Each new tetrahedron volume scales by its three radial factors.
        self.assertAlmostEqual(m["prism_m3"],(2-.9-1.15)/6,12)
        self.assertLess(m["sum_abs_volume_difference_m3"],1e-12)
