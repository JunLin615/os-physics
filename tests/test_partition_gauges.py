import numpy as np
from test_partition_contact import case
from os_physics import project, segment_store
from tempfile import TemporaryDirectory
import unittest
from copy import deepcopy

def shell_job():
    j = case()
    m = j['reference']
    m['nodes_m'][4] = [.25,.25,.125]
    m['tetrahedra'] = [[0,1,2,4],[0,3,1,4],[0,2,3,4],[1,3,2,4],[5,7,6,8]]
    m['cell_bodies'] = ['bar']*4+['seat']
    m['cell_regions'] = ['A']*4+['C']
    m["faces"].update(top=[c[:3] for c in m['tetrahedra'][:4]],side=[[6,7,8]])
    j["surfaces"] = dict(top=["bar","A"],base=["seat","C"],side=["seat","C"])
    j["fields"]["bar"].pop("B")
    f = j['fields']['bar']['A']
    for k in ['nodes','temperature_K','displacement_m']:
        f[k].append(4 if k=='nodes' else f[k][0])
    j["edits"][0]["fill"]["bar"].pop("B")
    s = j["edits"][1]
    s.pop("rebuilt")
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
    return j


def gauges_job():
    from test_partition_surfaces import job
    j = job()
    del j["surfaces"]
    j["reference"]["faces"]["pair"] = [[0,1,2],[1,2,4]]
    j["gauges"] = dict(pair=["bar",["A","B"]],top=["bar","A"])
    first,second,third = j["edits"]
    for s in (second,third):
        del s["advance"]
    first["replace_cells"] = [3]
    third["replace"] = [["bar","A"]]
    return j


class GaugeTest(unittest.TestCase):
    def test_shell(self):
        rows = project.run(shell_job(),"partition_history")["history"]
        cols = rows[1]["surfaces"]["top"]["columns"]
        self.assertEqual(len(cols["axes"]),4)
        step = rows[2]["interval"]["contact_steps"][0]
        transfer = step["skin_transfer"]["bar"]
        self.assertAlmostEqual(transfer["spring_before_J"],.001,12)
        self.assertAlmostEqual(transfer["wear"]["before"]["slip_J"],.048,12)
        self.assertGreater(transfer["spring_after_J"],0)
        for j,parents in enumerate(transfer["chart"]["parent_faces"]):
            self.assertEqual(list(parents),[str(j)])
        self.assertAlmostEqual(rows[2]["interval"]["imbalance_J"],0,9)

    def test_fragments(self):
        j = gauges_job()
        rows = project.run(j,"partition_history")["history"]
        first,second,third = [row["gauges"] for row in rows]
        # Half a unit right triangle replaced. Coarsening cannot restore it.
        self.assertAlmostEqual(first["pair"]["materials"]["A"]["lost_m2"],.25)
        for measure in first,second:
            self.assertAlmostEqual(measure["top"]["area_m2"],.25)
            self.assertAlmostEqual(measure["pair"]["area_m2"],.25+np.sqrt(3)/2)
            self.assertAlmostEqual(measure["pair"]["mean_K"],
                                   (302*.25+306*np.sqrt(3)/2)/(.25+np.sqrt(3)/2))
        self.assertIsNone(third["top"]["mean_K"])
        self.assertEqual(third["top"]["status"],"lost")
        self.assertAlmostEqual(third["pair"]["mean_K"],306.)
        with TemporaryDirectory() as tmp:
            path = tmp+"/journal.db"
            segment_store.create(path,j,analysis="partition_history",source="synthetic",revision="a")
            page = segment_store.advance(path,revision="a",budget=1)
            segment_store.advance(path,revision="a",checkpoint=page["checkpoint"])
            self.assertEqual(segment_store.sample(path,2)["result"]["history"],rows[2:])

    def test_split(self):
        j = gauges_job()
        del j["edits"][0]["replace_cells"]
        row = project.run(j,"partition_history")["history"][0]
        pieces = row["gauges"]["top"]["fragments"]
        self.assertEqual([p["area_m2"] for p in pieces],[.25,.25])
        self.assertEqual([p["root"] for p in pieces],[0,0])
