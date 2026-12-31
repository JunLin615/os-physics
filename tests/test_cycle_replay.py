import json
import unittest

from os_physics import examples,project
from test_stage_variation import hot


class CycleReplay(unittest.TestCase):
    def test_resume_confirmation(self):
        case = examples.load("analysis/stage_cycles")
        full = project.run(case,"stage_cycles")
        first = project.run(dict(case,max_cycles=7),"stage_cycles")
        self.assertEqual(first["comparisons"][-1]["consecutive"],1)
        resume = dict(case,checkpoint=first["checkpoint"])
        last = project.run(resume,"stage_cycles")
        self.assertTrue(last["confirmed"])
        self.assertEqual(first["comparisons"]+last["comparisons"],full["comparisons"])
        self.assertEqual(last["last"],full["last"])
        with self.assertRaisesRegex(ValueError,"checkpoint"):
            project.run(dict(resume,confirmations=1),"stage_cycles")

    def test_sampled(self):
        job = hot()
        job["motion"]["times_s"][-1] = .0008
        job["travel_m"][1] = [1e-7]
        spec = dict(job=job,limits={"pose_m_rad":1.},queue_tolerance_N=0.,
                    max_cycles=3,confirmations=2,event_tolerance_s=1e-7)
        full = project.run(spec,"stage_cycles")
        first = project.run(dict(spec,max_cycles=1),"stage_cycles")
        result = project.run(dict(spec,checkpoint=json.loads(json.dumps(first["checkpoint"]))),
                             "stage_cycles")
        self.assertEqual(result["comparisons"],full["comparisons"][1:])
        self.assertEqual(result["checkpoint"],full["checkpoint"])

    def test_manifold(self):
        case = examples.load("analysis/parallel_cycle")
        record = project.record(case,analysis="parallel_cycle",source="synthetic",revision="test",
                                readings={"steps/0/port_in_m3/0":dict(unit="m3",absolute=0)})
        self.assertTrue(project.replay(record)["within"])
