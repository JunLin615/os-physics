from copy import deepcopy
from unittest import TestCase
from unittest.mock import patch

from os_physics import bench, examples, import_contact, ray_monitor, surface_contact


class Continuation(TestCase):
    def test_extend_and_trigger_once(self):
        request = examples.load("analysis/recovery_pulse")
        accepted = []
        advance = surface_contact._advance

        def record(**args):
            result = advance(**args)
            if "times_s" in result:
                accepted.append((args.get("start", 0), len(result["history"])))
            return result

        with patch.object(surface_contact, "_advance", side_effect=record):
            report = bench.solve(**request)
        self.assertEqual(accepted, [(0, 19), (19, 1), (20, 1)])
        self.assertEqual(report["trigger"]["time_s"], 721)
        self.check_replay(request, report)

    def test_extended_volume_ledger(self):
        request = dict(bench.example(), max_extensions=2)
        request["assembly"]["stages"][-1]["volume_loads"] = [
            dict(body="hot", region="pad", power_W_m3=100)]
        report = bench.solve(**request)
        self.assertEqual(report["extensions"], 2)
        self.check_replay(request, report)

    def check_replay(self, request, report):
        job = deepcopy(request["assembly"])
        for _ in range(report["extensions"]):
            job["stages"].append(deepcopy(job["stages"][-1]))
            clock = job["thermal"]["times_s"]
            clock.append(clock[-1]+request["extension_s"])
        if "trigger" in request:
            job["vibration"] = dict(request["trigger"], stage=len(job["stages"])-1)
        direct = import_contact.solve(**job)
        self.assertEqual(report["mount"], direct)
        faces = direct["observations"]
        sensor = ray_monitor.solve(near=faces[request["near"]], far=faces[request["far"]],
                                   **request["detector"])
        self.assertEqual(report["samples"], sensor["samples"])

    def test_restart_inside_extension(self):
        from tempfile import TemporaryDirectory
        from os_physics.field_store import Journal
        job = examples.load("analysis/recovery_pulse")
        options = dict(job, source="synthetic", revision="run1")
        append = Journal.append
        def interrupt(log,row):
            if log.count == 20:
                raise RuntimeError("interrupt")
            append(log,row)
        with TemporaryDirectory() as root:
            with patch.object(Journal,"append",interrupt), self.assertRaisesRegex(RuntimeError,"interrupt"):
                bench.journal(root+"/run",**options)
            with self.assertRaisesRegex(ValueError,"changed"):
                bench.journal(root+"/run",resume=True,**dict(options,limit_K=.5))
            result = bench.journal(root+"/run",resume=True,**options)
            self.assertEqual(result, bench.solve(**job))
            self.assertEqual(result["trigger"]["time_s"],721)

    def test_periodic_resume(self):
        from tempfile import TemporaryDirectory
        from os_physics import posts
        job = dict(posts.periodic(), cycles=3, max_extra_cycles=4)
        with TemporaryDirectory() as root:
            kw = dict(job, source="synthetic", revision="run1")
            result = bench.journal(root+"/run",**kw)
            self.assertEqual(result["continuation"]["completed_cycles"],5)
            self.assertEqual(result, bench.journal(root+"/run",resume=True,**kw))
            self.assertEqual(result, bench.solve(**job))
