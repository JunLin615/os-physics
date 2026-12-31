import math
from tempfile import TemporaryDirectory
import unittest

from os_physics import event_pulse, examples, project, segment_store


class Events(unittest.TestCase):
    def test_brackets(self):
        case = examples.load("analysis/event_pulse")
        r = event_pulse.solve(**case)
        first,second = r["steps"]
        discrete = math.sqrt(.002/2.5)
        lo,hi = first["events"][0]["bracket_s"]
        self.assertLessEqual(lo,discrete)
        self.assertGreaterEqual(hi,discrete)
        self.assertEqual(second["event_count"],1)
        self.assertGreater(second["events"][0]["bracket_s"][0],.04)
        final = second["pieces"][-1]["result"]["steps"][0]
        self.assertEqual(final["stops"]["force_N"],[0.])
        self.assertAlmostEqual(first["drive_J"]+second["drive_J"],final["energy_J"],places=14)
        # Continuous first arrival under a constant force on an undamped oscillator.
        exact = math.acos(2/3)/math.sqrt(1000)
        fine = event_pulse.solve(**dict(case,max_step_s=.005))
        a,b = fine["steps"][0]["events"][0]["bracket_s"]
        self.assertGreater(a,exact)
        self.assertLess(b-exact,hi-exact)
        with self.assertRaisesRegex(ValueError,"unresolved"):
            event_pulse.solve(**dict(case,max_substeps=1))

    def test_command_restart(self):
        case = examples.load("analysis/event_pulse")
        direct = project.run(case,"event_pulse")
        with TemporaryDirectory() as root:
            path = root+"/events"
            segment_store.create(path,case,analysis="event_pulse",revision="t",source="synthetic")
            args = dict(revision="t",fields=["steps/0/event_count"])
            a = segment_store.advance(path,budget=1,**args)
            b = segment_store.advance(path,checkpoint=a["checkpoint"],**args)
            self.assertEqual(b["summary"]["steps/0/event_count"]["sum"],2)
            self.assertEqual(segment_store.sample(path,1)["result"]["restart"],direct["restart"])
            self.assertTrue(segment_store.advance(path,replay=True,**args)["complete"])
