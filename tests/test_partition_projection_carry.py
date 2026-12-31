from copy import deepcopy
from tempfile import TemporaryDirectory
import unittest

from os_physics import project, segment_store
from test_partition_skin import cut


def edited():
    job = cut()
    for step in job["edits"][1:]:
        f = step["advance"]["follower"]
        f.update(projection_windows=True,projection_step_s=1e-12,release_heat=True)
        f["pairs"][0]["competition"] = "minimum_gap"
        f["pairs"][0]["friction"]["wear_m3_J"] = 1e-6
    f["translations_m"] = [dict(bar=[1.005,0,-.011])]
    return job


class ProjectionCarry(unittest.TestCase):
    def test_depart(self):
        job = edited()
        history = project.run(job,"partition_history")["history"]
        r = history[2]["interval"]
        steps = r["contact_steps"]
        transfer = steps[0]["skin_transfer"]["bar"]
        self.assertAlmostEqual(transfer["spring_after_J"],.0005,12)
        self.assertAlmostEqual(transfer["wear"]["retained"]["wear_m3"],.024e-6,15)
        # Three sites of 1/12 m², already at the Coulomb limit after transfer.
        travel = .75+.5+.25-3*.005
        self.assertAlmostEqual(sum(s["contact"]["normal_impulse_Ns"] for s in steps),
                               100*travel/12,10)
        self.assertAlmostEqual(r["released_J"],.0005,11)
        self.assertAlmostEqual(r["contact_J"],20*travel/12+.0005,10)
        self.assertAlmostEqual(r["imbalance_J"],0.,10)
        self.assertAlmostEqual(steps[-1]["contact"]["located_slip_J"],.024+20*travel/12,10)
        with TemporaryDirectory() as root:
            db = root+"/edit.db"
            segment_store.create(db,job,analysis="partition_history",revision="a",source="synthetic")
            first = segment_store.advance(db,revision="a",budget=2)
            segment_store.advance(db,revision="a",checkpoint=first["checkpoint"])
            self.assertEqual(segment_store.sample(db,2)["result"]["history"],history[2:])

    def test_end_at_touch(self):
        job = edited()
        step = job["edits"][-1]
        step["advance"]["follower"]["translations_m"] = [dict(bar=[.0051,0,-.01])]
        resume = deepcopy(step)
        resume["time_s"] = 3
        job["edits"].append(resume)
        r = project.run(job,"partition_history")["history"][3]["interval"]
        transfer = r["contact_steps"][0]["skin_transfer"]["bar"]
        self.assertAlmostEqual(transfer["before"]["partners"]["seat"]["pressed_m2"],.25)
        self.assertEqual(transfer["after"]["partners"]["seat"]["pressed_m2"],0.)
        self.assertAlmostEqual(transfer["spring_before_J"],.25*.5*1e5*.0001**2,12)
        self.assertAlmostEqual(r["projection_windows"]["normal_impulse_Ns"],0.)

    def test_decay_to_reentry(self):
        from math import log
        from test_partition_projection import traverse
        from test_partition_windows import interval
        job = traverse()
        a = job["edits"][1]["advance"]
        a["substeps"] = 4
        f = a["follower"]
        f["pairs"][0]["friction"]["reentry_rate_per_s"] = 2*log(2)
        f.update(start_m=dict(bar=[0,0,-.011]),projection_step_s=1e-12,
                 translations_m=[dict(bar=[x,0,z]) for x,z in
                                 [(.0002,-.01),(.001,0),(.002,-.01),(.0021,-.011)]])
        r = interval(job)
        # 50 Pa mean pressure on both pressed spans. The 100 µm spring
        # relaxes to 50 µm over the 0.5 s absence. Returning adds 100 µm.
        end = r["contact_steps"][-1]["contact"]
        self.assertTrue(all(s["transport"]=="reentered" for s in end["samples"]))
        self.assertAlmostEqual(end["slip_work_J"],.5*10*.00005,12)
        self.assertAlmostEqual(r["contact_J"],.5*10*.00015,12)
        f["release_heat"] = True
        with self.assertRaisesRegex(ValueError,"release_heat"):
            interval(job)
