from copy import deepcopy
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from os_physics import partition_contact, project, segment_store
from test_partition_contact import case
from test_partition_memory import memory


def cut():
    job = case()
    step = job["edits"][1]
    step["advance"]["follower"]["carry"] = True
    mesh = step["rebuilt"] = deepcopy(job["reference"])
    mesh["nodes_m"][1][0] = .5
    resume = deepcopy(step)
    resume["time_s"] = 2
    motion = resume["advance"]
    motion["substeps"] = 1
    f = motion["follower"]
    f["translations_m"] = [dict(bar=[.0051,0,-.011])]
    f["expected"] = partition_contact.registration(mesh,fixed=motion["fixed"],skins=f["skins"])
    job["edits"].append(resume)
    return job


class PartitionSkin(unittest.TestCase):
    def test_cut_restart(self):
        job = cut()
        history = project.run(job,"partition_history")["history"]
        step = history[2]["interval"]["contact_steps"][0]
        report = step["skin_transfer"]["bar"]
        self.assertAlmostEqual(report["materials"]["A"]["carried_m2"],.25)
        self.assertAlmostEqual(report["spring_before_J"],.001)
        self.assertAlmostEqual(report["discarded_J"],.0005)
        self.assertAlmostEqual(report["spring_after_J"],.0005)
        self.assertAlmostEqual(report["projection_change_J"],0.)
        self.assertAlmostEqual(step["contact"]["slip_work_J"],.0005)
        self.assertAlmostEqual(step["state"]["cumulative_slip_J"],.0485)
        with TemporaryDirectory() as root:
            db = root+"/job.db"
            segment_store.create(db,job,analysis="partition_history",revision="a",source="synthetic")
            first = segment_store.advance(db,revision="a",budget=2)
            segment_store.advance(db,revision="a",checkpoint=first["checkpoint"])
            self.assertEqual(segment_store.sample(db,2)["result"]["history"],history[2:])
            self.assertTrue(segment_store.advance(db,revision="a",replay=True)["complete"])

    def test_replace(self):
        job = cut()
        job["capacity_J_m3K"]["D"] = 72.
        for step in job["edits"][1:]:
            step["rebuilt"]["cell_regions"][-1] = "D"
            step["fill"] = deepcopy(step["fill"])
            step["fill"]["seat"]["D"] = step["fill"]["seat"].pop("C")
        motion = step["advance"]
        motion["conductivity_W_mK"]["D"] = 3
        motion["material"]["D"] = motion["material"]["C"]
        f = motion["follower"]
        f["expected"] = partition_contact.registration(step["rebuilt"],fixed=motion["fixed"],skins=f["skins"])
        record = project.run(job,"partition_history")["history"][2]["interval"]["contact_steps"][0]
        report = record["skin_transfer"]["bar"]
        self.assertAlmostEqual(report["discarded_J"],.001)
        self.assertAlmostEqual(report["fresh_pressed_reference_m2"],.25)
        self.assertAlmostEqual(record["contact"]["slip_work_J"],0.)

    def test_inertial_frame(self):
        job = case()
        memory(dict(fields=job["fields"],fill=job["edits"][0]["fill"]))
        for group in job["fields"].values():
            for row in group.values():
                row["memory"]["eigenstrain"] = [[0]*6]
        step = job["edits"][1]
        advance = step["advance"]
        for mat in advance["material"].values():
            mat.update(rho_kg_m3=1200,alpha_per_K=0.)
        f = advance["follower"]
        advance["fixed"] = []
        f["expected"] = partition_contact.registration(job["reference"],fixed=[],skins=f["skins"])
        f.update(carry=True,start_m={},translations_m=[dict(bar=[x,0,0]) for x in (.001,.004)])
        resume = deepcopy(step)
        resume["time_s"] = 2.
        resume["advance"]["follower"].pop("start_m")
        job["edits"].append(resume)
        end = project.run(job,"partition_history")["history"][2]["interval"]["structure"]
        np.testing.assert_allclose(end["absolute_velocity_m_s"],[[.01,0,0]]*9,atol=1e-11)
        np.testing.assert_allclose(end["current_m"],np.asarray(job["reference"]["nodes_m"])+[.02,0,0],
                                   atol=1e-11)
        self.assertAlmostEqual(end["kinetic_J"],.5*1200*1.99/6*.01**2)
