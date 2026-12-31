"""Spatial multiplicity of radial paths, independently integrated by sections."""
import unittest

import numpy as np
from scipy.integrate import quad

from os_physics import project
from test_partition_auto import job
from test_partition_remesh import bore
from test_partition_sweeps import swap


def crossing():
    def pads(z):
        nodes,faces,cells = [],{},[]
        for i,name in enumerate(("left","mid","right")):
            x = (i-1)*1.5*(4*z-3)
            nodes.extend([[x,0,z],[x+z,0,z],[x,z,z],[x,0,z-.2]])
            faces[name] = [[4*i+j for j in range(3)]]
            cells.append([4*i+j for j in (2,1,0,3)])
        return dict(frame="bench",nodes_m=nodes,tetrahedra=cells,faces=faces,
                    cell_regions=["A"]*3,cell_bodies=["bar"]*3)
    case = job(pads(1.),pads(.5))
    case["gauges"] = {k:["bar","A"] for k in case["reference"]["faces"]}
    step = case["edits"][0]
    step["radial_origins_m"] = dict(left=[4.5,0,0],mid=[0,0,0],right=[-4.5,0,0])
    step["sweep_coverage"] = dict(gauges=list(case["gauges"]))
    return case


def run(case):
    return project.run(case,"partition_history")["history"][0]["sweep_coverage"]


class Coverage(unittest.TestCase):
    def test_sections(self):
        case = crossing()
        result = run(case)
        def section(k):
            return quad(lambda z: max(z-1.5*k*abs(4*z-3),0.)**2/2,.5,1.,
                        points=[4.5*k/(6*k+1),.75,4.5*k/(6*k-1)])[0]
        one = (1-.5**3)/6
        pair,triple = section(1),section(2)
        self.assertEqual(result["status"],"resolved")
        self.assertEqual(len({tuple(r["gauges"]) for r in result["intersections"]}),4)
        self.assertAlmostEqual(result["gross_m3"],3*one,13)
        self.assertAlmostEqual(result["union_m3"],3*one-2*pair,13)
        self.assertAlmostEqual(result["multiple_m3"],2*pair-triple,13)
        np.testing.assert_allclose(result["by_multiplicity_m3"],
            [3*one-4*pair+triple,2*(pair-triple),triple],rtol=1e-12)
        # A clipped triangle may be triangulated into several pieces.
        triples = [r for r in result["intersections"] if len(r["gauges"])==3]
        self.assertAlmostEqual(sum(h["volume_m3"] for h in triples),triple,13)
        for hit in triples:
            self.assertEqual(hit["gauges"],["left","mid","right"])
            self.assertEqual(len(hit["fragments"]),3)
            self.assertEqual(hit["directions"],["retreat"]*3)
            self.assertTrue(.5<hit["centroid_m"][2]<1.)

    def test_mixed_and_selection(self):
        case = crossing()
        step = case["edits"][0]
        step["sweep_coverage"]["gauges"] = ["mid","left"]
        step["radial_origins_m"]["mid"] = dict(
            before=["a"],after=["a"],centers_m=dict(a=[0,0,0]))
        a = case["reference"]["nodes_m"]
        b = step["rebuilt"]["nodes_m"]
        a[:4],b[:4] = b[:4],a[:4]
        result = run(case)
        hit, = result["intersections"]
        self.assertEqual(hit["directions"],["retreat","advance"])
        self.assertEqual(hit["groups"],["a",None])
        self.assertAlmostEqual(result["multiple_m3"],hit["volume_m3"])
        self.assertAlmostEqual(result["gross_m3"],2*(1-.5**3)/6)

    def test_atlas(self):
        for case,expected in ((swap(),1/56),(bore(),0.)):
            case["edits"][0]["sweep_coverage"] = dict(gauges=["top"])
            result = run(case)
            self.assertAlmostEqual(result["multiple_m3"],expected,13)
            self.assertAlmostEqual(result["union_m3"],result["gross_m3"]-expected,13)

    def test_order_and_limit(self):
        case = crossing()
        selection = case["edits"][0]["sweep_coverage"]
        selection["max_order"] = 2
        report = run(case)
        self.assertEqual(report["status"],"unresolved")
        self.assertEqual(report["failure"]["reason"],"max_order")
        self.assertNotIn("union_m3",report)
        selection["max_multiple_m3"] = 1.
        with self.assertRaisesRegex(ValueError,"unresolved"):
            run(case)
        selection["max_order"] = 3
        self.assertEqual(run(case)["status"],"resolved")
        selection["max_multiple_m3"] = 0.
        with self.assertRaisesRegex(ValueError,"exceeds"):
            run(case)

    def test_identical_paths(self):
        case = crossing()
        step = case["edits"][0]
        names = ["a","b","c","d"]
        for mesh in (case["reference"],step["rebuilt"]):
            mesh["faces"] = {name:mesh["faces"]["mid"] for name in names}
        case["gauges"] = {name:["bar","A"] for name in names}
        step["radial_origins_m"] = {name:[0,0,0] for name in names}
        step["sweep_coverage"] = dict(gauges=names)
        self.assertEqual(run(case)["status"],"unresolved")
        step["sweep_coverage"]["max_order"] = 4
        result = run(case)
        one = (1-.5**3)/6
        np.testing.assert_allclose(result["by_multiplicity_m3"],[0.,0.,0.,one],atol=1e-14)
        self.assertAlmostEqual(result["multiple_m3"],one,13)
        self.assertAlmostEqual(result["union_m3"],one,13)

    def test_validation(self):
        case = crossing()
        for spec in (None,{},dict(gauges=["mid"],noise=True),dict(gauges=["mid"]*2),
                     dict(gauges=["wrong"]),dict(gauges=["left"],max_order=True),
                     dict(gauges=["right"],max_multiple_m3=-1.)):
            case["edits"][0]["sweep_coverage"] = spec
            with self.assertRaises(ValueError):
                run(case)
