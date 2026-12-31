import unittest
from tempfile import TemporaryDirectory

import numpy as np

from os_physics import partition_contact, partition_edit, project, segment_store
from test_partition_contact import case
from test_partition_edit import job


def memory(j):
    for group in j["fields"].values():
        for m,v in group.items():
            v["memory"] = dict(velocity_m_s=[[.01,0,0]]*4,
                               eigenstrain=[[1e-4,0,0,0,0,0]],internal=dict(age_s=[6]))
    for group in j["fill"].values():
        for v in group.values():
            v["memory"] = dict(velocity_m_s=[0,0,0],eigenstrain=[0]*6,internal=dict(age_s=3))


class Memory(unittest.TestCase):
    def test_material(self):
        j = job()
        memory(j)
        result = partition_edit.solve(**j)["fields"]["bar"]
        a = result["A"]["memory"]
        self.assertAlmostEqual(a["eigenstrain"][0][0],1e-4*2/3)
        self.assertAlmostEqual(a["internal"]["age_s"][0],5.)
        self.assertAlmostEqual(np.mean(a["velocity_m_s"],axis=0)[0],.01*2/3)
        self.assertAlmostEqual(result["B"]["memory"]["internal"]["age_s"][0],6.)
        j["fill"]["bar"]["B"].pop("memory")
        with self.assertRaisesRegex(ValueError,"memory"):
            partition_edit.solve(**j)

    def test_preload_and_motion(self):
        j = case()
        memory(dict(fields=j["fields"],fill=j["edits"][0]["fill"]))
        step = j["edits"][1]["advance"]
        for mat in step["material"].values():
            mat.update(rho_kg_m3=1200,alpha_per_K=0.)
        step["follower"].pop("translations_m")
        r = project.run(j,"partition_history")["history"][1]["interval"]
        np.testing.assert_allclose(r["structure"]["stress_Pa"],[[-1200,-400,-400,0,0,0]]*3,atol=1e-9)
        for group in j["fields"].values():
            for row in group.values():
                row["memory"]["eigenstrain"] = [[0]*6]
        step["fixed"] = []
        f = step["follower"]
        f["expected"] = partition_contact.registration(j["reference"],fixed=[],skins=f["skins"])
        h = project.run(j,"partition_history")["history"]
        s = h[1]["interval"]["structure"]
        np.testing.assert_allclose(s["displacement_m"],[[.01,0,0]]*9,atol=1e-12)
        self.assertAlmostEqual(s["kinetic_J"],.5*1200*1.99/6*.01**2)
        with TemporaryDirectory() as root:
            db = root+"/job.db"
            segment_store.create(db,j,analysis="partition_history",revision="d",source="synthetic")
            first = segment_store.advance(db,revision="d",budget=1)
            segment_store.advance(db,revision="d",checkpoint=first["checkpoint"])
            self.assertEqual(segment_store.sample(db,1)["result"]["history"],h[1:])
            self.assertTrue(segment_store.advance(db,revision="d",replay=True)["complete"])
