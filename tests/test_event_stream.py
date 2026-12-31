from tempfile import TemporaryDirectory
import unittest

from os_physics import examples, event_pulse, project, segment_store as store


class Stream(unittest.TestCase):
    def test_resume_inside_command(self):
        case = dict(examples.load("analysis/event_pulse"),max_step_s=.01)
        direct = event_pulse.solve(**case)
        expected = [p for s in direct["steps"] for p in s["pieces"]]
        with TemporaryDirectory() as root:
            path = root+"/pulse"
            store.create(path,case,analysis="event_stream",source="synthetic",revision="r")
            def run(token=None,**kw):
                return store.advance(path,revision="r",fields=["steps/0/drive_J"],
                                     checkpoint=token,**kw)
            first = run(budget=3)
            self.assertIsNone(first["total"])
            self.assertEqual(first["processed_commands"],0)
            row = store.sample(path,2)["result"]["command"]
            self.assertEqual(row["event"],direct["steps"][0]["events"][0])
            self.assertGreater(row["cursor"][2],0)
            second = run(first["checkpoint"],budget=2)
            self.assertEqual(second["processed_commands"],1)
            partial = run(replay=True)
            self.assertIsNone(partial["total"])
            final = run()
            self.assertEqual(final["total"],len(expected))
            for i,p in enumerate(expected):
                got = store.sample(path,i)["result"]
                got.pop("command")
                self.assertEqual(got,p["result"])
            replay = run(replay=True,budget=3)
            self.assertEqual(run(replay["checkpoint"],replay=True)["summary"],final["summary"])

    def test_gates(self):
        job = examples.load("workflow/hot_readout")
        detector = job["steps"][-1]["case"]
        pulse = project.run(job,"workflow")["steps"]["pulse"]["case"]
        segments = pulse.pop("segments")
        case = examples.load("analysis/event_pulse")
        pulse["stops"] = case["model"]["stops"]
        case.update(model=pulse,segments=segments)
        with TemporaryDirectory() as root:
            readings = []
            for analysis in ("event_stream","event_pulse"):
                path = root+"/"+analysis
                store.create(path,case,analysis=analysis,source="test",revision="r")
                store.advance(path,revision="r")
                readings.append(store.expose(path,detector,near="optic",far="reference")["exposures"])
            self.assertEqual(*readings)
            self.assertAlmostEqual(readings[0][0]["near"]["captured_J"],6e-8,places=16)
