from copy import deepcopy
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from os_physics import partition_surfaces, project, segment_store
from test_partition_atlas import two_sides


def job():
    j = two_sides()
    mesh = j["reference"]
    mesh["faces"].update(lower=[[0,1,2]],side=[[0,1,3],[9,10,12]],end=[[1,2,4],[10,11,13]],
                         bottom=[[6,7,8]],lid=[[15,16,17]])
    j["surfaces"] = dict(top=["bar",["A","B"]],lower=["bar",["A","B"]],base=["seat","C"],
                         cap=["upper_seat","C"],side=["bar","A"],end=["bar","B"],
                         bottom=["seat","C"],lid=["upper_seat","C"])
    a = j["edits"][1]["advance"]
    a.pop("fixed")
    f = a["follower"]
    f.pop("expected")
    f.pop("identities")
    a["surface_loads"] = dict(fixed=dict.fromkeys(j["surfaces"],"xyz"),
                              pressure_Pa=dict(top=10),layer_flux_W_m2=dict(top=1))
    step = deepcopy(j["edits"][1])
    step["time_s"] = 2.
    step["advance"]["follower"]["translations_m"] = [
        dict(bar=[x,0,-.011],upper_seat=[0,0,-.022]) for x in (.006,.007)]
    j["edits"].append(step)
    return j


class Facets(unittest.TestCase):
    def test_resume(self):
        j = job()
        rows = project.run(j,"partition_history")["history"]
        cap = rows[1]["surfaces"]["top"]
        self.assertEqual(cap["materials"],["A","B","B"]*2)
        self.assertEqual(cap["incident_faces"],[[0]]*3+[[1]]*3)
        self.assertAlmostEqual(cap["mean_normal_m"],0.)
        self.assertAlmostEqual(rows[1]["surfaces"]["lower"]["area_m2"],cap["area_m2"]/2)
        self.assertGreater(cap["mean_K"],300)
        interval = rows[2]["interval"]
        self.assertAlmostEqual(interval["input_J"],cap["area_m2"])
        carry = interval["contact_steps"][0]["skin_transfer"]["bar"]
        self.assertGreater(carry["spring_after_J"],0.)
        self.assertAlmostEqual(carry["wear"]["before"]["slip_J"],.096)
        self.assertEqual(carry["chart"]["after_identities"],["0"]*3+["1"]*3)
        self.assertEqual(carry["chart"]["parent_faces"][1],{})
        with TemporaryDirectory() as tmp:
            path = tmp+"/journal.db"
            segment_store.create(path,j,analysis="partition_history",source="synthetic",revision="a")
            page = segment_store.advance(path,revision="a",budget=2)
            segment_store.advance(path,revision="a",checkpoint=page["checkpoint"])
            self.assertEqual(segment_store.sample(path,2)["result"]["history"],rows[2:])

    def test_unexpected(self):
        j = job()
        j["surfaces"]["top"][1] = "A"
        with self.assertRaisesRegex(ValueError,"unregistered exposed"):
            project.run(j,"partition_history")

    def test_traction(self):
        j = job()
        loads = dict(fixed={},traction_Pa=dict(base=dict(origin_m=[0]*3,value_Pa=[0]*3,
                     gradient_Pa_m=[[12,0,0],[0]*3,[0]*3])),pressure_Pa=dict(base=2))
        compiled = partition_surfaces.compile_loads(j["reference"],j["surfaces"],dict(surface_loads=loads))
        # Integral of 12*x times each basis on a unit right triangle.
        np.testing.assert_allclose(np.array(compiled["loads_N"])[5:8],
                                   [[.5,0,-1/3],[1,0,-1/3],[.5,0,-1/3]])


class Fold(unittest.TestCase):
    def test_common_direction(self):
        from os_physics._partition_facets import direction
        before = np.array([[0.,0.,-10.],[.8,0.,.6]])
        after = np.array([[0.,0.,-1.],[.6,0.,.8]])
        self.assertLess(before.sum(axis=0) @ before[1],0.)
        axis,mode = direction(before,after)
        self.assertEqual(mode,"hemisphere")
        self.assertAlmostEqual(axis[1],0.,13)
        self.assertGreater(np.min(np.vstack((before,after)) @ axis),0.)
        with self.assertRaisesRegex(ValueError,"common outward"):
            direction(before,[[0.,0.,1.]])

    def test_shared_edge(self):
        from test_partition_contact import case
        j = case()
        m = j["reference"]
        m["nodes_m"][3:5] = [[.5,.5,.5],[1,1,.0005]]
        m["nodes_m"][5:8] = [[-1,-1,-.01],[4,-1,-.01],[-1,4,-.01]]
        m["tetrahedra"][1] = [1,4,2,3]
        m["cell_regions"][1] = "A"
        m["faces"].update(top=[[0,1,2],[1,4,2]],side=[[0,1,3]],base2=[[6,7,8]],gauge=[[1,4,2]])
        j["surfaces"] = dict(top=["bar","A"],side=["bar","A"],gauge=["bar","A"],base=["seat","C"],base2=["seat","C"])
        j["fields"]["bar"].pop("B")
        for k in ['nodes','temperature_K','displacement_m']:
            j["fields"]["bar"]["A"][k].append(4 if k=='nodes' else j["fields"]["bar"]["A"][k][0])
        j["edits"][0]["fill"]["bar"].pop("B")
        s = j["edits"][1]
        s.pop('rebuilt')
        s.update(retreat=['bar'])
        a = s['advance']
        a.pop('fixed')
        a.update(interfaces=[],surface_loads=dict(fixed=dict.fromkeys(j["surfaces"],"xyz")))
        f = a["follower"]
        f.pop("expected")
        f["pairs"][0]["friction"]["wear_m3_J"] = .001
        f.update(carry=True)
        step = deepcopy(s)
        step["time_s"] = 2.
        step["advance"]["follower"]["translations_m"] = [dict(bar=[x,0,-.011]) for x in (.006,.007)]
        j["edits"].append(step)
        rows = project.run(j,"partition_history")["history"]
        areas = []
        for row in rows[1:]:
            gauge = row["surfaces"]["gauge"]
            skin = row["surfaces"]["top"]
            self.assertEqual(skin["columns"]["before"],["0","0"])
            self.assertEqual(gauge["parent_cells"],[1])
            p,q,r = np.asarray(row["retreat"]["rebuilt"]["nodes_m"])[gauge["triangles"][0]]
            # Heron's formula on the edited gauge.
            lengths = np.linalg.norm([q-p,r-q,p-r],axis=1)
            h = lengths.sum()/2
            self.assertAlmostEqual(gauge["area_m2"],np.sqrt(h*np.prod(h-lengths)),13)
            areas.append(gauge["area_m2"])
        self.assertGreater(areas[0],areas[1])
