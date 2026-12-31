from copy import deepcopy
from tempfile import TemporaryDirectory
import unittest
import json
import subprocess
import sys

import numpy as np

from os_physics import archive_monitor, partition_surfaces, project, segment_store
from test_partition_contact import case


def job():
    j = case()
    mesh = j["reference"]
    mesh["faces"].update(bottom=[[6,7,8]],side=[[0,1,3]],end=[[1,2,4]])
    j["surfaces"] = dict(top=["bar","A"],base=["seat","C"],bottom=["seat","C"],
                         side=["bar","A"],end=["bar","B"])
    refined = deepcopy(mesh)
    refined["faces"] = {}
    refined["nodes_m"].append([.5,0,0])
    refined["tetrahedra"][0] = [0,9,2,3]
    refined["tetrahedra"].append([9,1,2,3])
    refined["cell_bodies"].append("bar")
    refined["cell_regions"].append("A")
    j["edits"][0]["rebuilt"] = refined
    j["edits"][1]["rebuilt"] = dict(mesh,faces={})
    a = j["edits"][1]["advance"]
    a.pop("fixed")
    a["follower"].pop("expected")
    a["surface_loads"] = dict(fixed=dict.fromkeys(j["surfaces"],"xyz"),
        force_N=dict(top=[0,0,3]),layer_W=dict(top=4),
        changes=[dict(time_s=.25,layer_W=dict(bottom=2)),dict(time_s=.75,force_N={})])
    j["edits"].append(dict(j["edits"][1],time_s=2.))
    return j


class Rebind(unittest.TestCase):
    def test_clock(self):
        j = job()
        result = project.run(j,"partition_history")
        self.assertEqual(result,json.loads(subprocess.check_output(
            [sys.executable,"-m","os_physics","--analysis","partition_history","-"],
            input=json.dumps(j).encode())))
        first,second,third = result["history"]
        self.assertEqual(first["surfaces"]["top"]["parents_m2"],[{"0":.25}]*2)
        self.assertEqual(second["surfaces"]["top"]["parents_m2"],[{"0":.25,"1":.25}])
        mesh = j["edits"][0]["rebuilt"]
        loads = partition_surfaces.compile_loads(partition_surfaces.attach(mesh,first["surfaces"]),
                                                 j["surfaces"],j["edits"][1]["advance"])
        np.testing.assert_allclose(np.asarray(loads["loads_N"])[[0,1,2,9],2],[.5,.5,1,1])
        for row in (second,third):
            i = row["interval"]
            self.assertEqual(i["substeps"],4)
            self.assertAlmostEqual(i["materials"]["bar"]["A"]["input_J"],1.)
            self.assertAlmostEqual(i["materials"]["seat"]["C"]["input_J"],1.5)
            self.assertAlmostEqual(i["imbalance_J"],0.)
        with TemporaryDirectory() as tmp:
            db = tmp+"/mesh.db"
            segment_store.create(db,j,analysis="partition_history",source="synthetic",revision="a")
            page = segment_store.advance(db,revision="a",budget=1)
            segment_store.advance(db,revision="a",checkpoint=page["checkpoint"])
            self.assertTrue(segment_store.advance(db,revision="a",replay=True)["complete"])
            observations={k:dict(face=f,datum=["seat","bottom"]) for k,f in
                          (("a",["bar","top"]),("b",["seat","bottom"]))}
            spec = partition_surfaces.bindings(j["surfaces"],observations,[1,2])
            detector = dict(frame="bench",source="synthetic",origin_m=[.2,.2,1],direction=[0,0,-1],
                            axes=[[1,0,0],[0,-1,0]],baseline_m=.6,
                            spot=dict(offsets_m=[[0,0]],power_W=[1],
                                      near=dict(responsivity_A_W=1),far=dict(responsivity_A_W=1)))
            row, = archive_monitor.expose(db,partition=spec,detector=detector,
                near="a",far="b",windows_s=[[0,2]])["exposures"]
            self.assertEqual(row["knots_s"],[0.,.25,.5,.75,1.,1.,1.25,1.5,1.75,2.])
            # Each second, x=0 on [0,.5] then a linear ramp to 5 mm.
            mean = .5*(1.-.5)*.005
            self.assertAlmostEqual(row["reading_rad"][0],np.arctan2(mean,.6),12)
            self.assertAlmostEqual(row["covered_slip_J"],.096,11)

    def test_folded(self):
        j = job()
        # Entire closed tetrahedral skin cannot be a graph along one axis.
        j["reference"]["faces"]["shell"] = [[5,6,7],[5,6,8],[5,7,8],[6,7,8]]
        j["surfaces"]["shell"] = ["seat","C"]
        j["edits"] = j["edits"][:1]
        shell = project.run(j,"partition_history")["history"][0]["surfaces"]["shell"]
        expected = .5+.99+.5*np.sqrt(1+2*.99**2)
        self.assertAlmostEqual(shell["area_m2"],expected)
        self.assertEqual(len(shell["triangles"]),4)

    def test_disappear(self):
        j = job()
        step = j["edits"][0]
        step["replace_cells"] = [3]
        with self.assertRaisesRegex(ValueError,"replaced surface"):
            project.run(j,"partition_history")
        step.pop("replace_cells")
        step["rebuilt"]["faces"]["top"] = [[0,9,2]]
        with self.assertRaisesRegex(ValueError,"conflicting"):
            project.run(j,"partition_history")
        step["rebuilt"]["faces"] = {}
        step["rebuilt"]["nodes_m"][9][2] = .01
        with self.assertRaisesRegex(ValueError,"missing"):
            project.run(j,"partition_history")
