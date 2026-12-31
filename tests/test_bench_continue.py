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
            recent = bench.rolling(root+"/run",3)
            self.assertEqual(recent["nominal_cycles"],3)
            for row, full in zip(recent["rows"],result["repetition"]["rows"][2:],strict=True):
                for key in ("cycle","end_s","input_J","slip_work_J"):
                    self.assertEqual(row[key],full[key])
            with self.assertRaisesRegex(ValueError, "window"):
                bench.rolling(root+"/run",1,through=6)
            from pathlib import Path
            Path(root+"/run/periods.json").rename(root+"/saved")
            self.assertEqual(bench.rolling(root+"/run",1)["rows"][0]["cycle"],3)
            self.assertEqual(result, bench.journal(root+"/run",resume=True,**kw))
            self.assertEqual(bench.rolling(root+"/run",3),recent)
            self.assertEqual(result, bench.solve(**job))

    def test_rolling(self):
        from tempfile import TemporaryDirectory
        from os_physics import posts, field_store
        job = dict(posts.periodic(),cycles=3,max_extra_cycles=0)
        with TemporaryDirectory() as root:
            path = root+"/run"
            report = bench.journal(path,source="synthetic",revision="v1",**job)
            with patch.object(field_store,"_read_step",wraps=field_store._read_step) as read:
                recent = bench.rolling(path,2)
                self.assertEqual(read.call_count,2*(len(job["assembly"]["stages"])-1))
            for row,full in zip(recent["rows"],report["repetition"]["rows"][1:],strict=True):
                for key in ("cycle","end_s","input_J","slip_work_J"):
                    self.assertEqual(row[key],full[key])
            self.assertGreater(recent["statistics"]["sampled_core_peak_K"]["mean"],0)
            self.assertEqual(bench.rolling(path,1,through=2)["rows"],recent["rows"][:1])
            with open(path+"/step-000000001/row.json","a") as f:
                f.write(" ")
            self.assertEqual(bench.rolling(path,2),recent)
            with self.assertRaisesRegex(ValueError,"checksum"):
                bench.rolling(path,3)

    def test_stream_cycles(self):
        from tempfile import TemporaryDirectory
        from os_physics import posts, field_store
        job = dict(posts.periodic(),cycles=3,max_extra_cycles=0)
        kw = dict(source="synthetic", revision="v1")
        with TemporaryDirectory() as root:
            path = root+"/stream"
            expected = bench.journal(root+"/full",**job,**kw)["mount"]["result"]["history"]
            assembly = job["assembly"]
            original = deepcopy(assembly)
            bench.stream_cycles(path,assembly,3,through=1,**kw)
            self.assertEqual(bench.rolling(path,1)["rows"][0]["cycle"],1)
            append = field_store.Journal.append
            def interrupt(log,row):
                append(log,row)
                raise KeyboardInterrupt
            with patch.object(field_store.Journal,"append",interrupt), self.assertRaises(KeyboardInterrupt):
                bench.stream_cycles(path,assembly,3,resume=True,**kw)
            self.assertEqual(bench.rolling(path,1)["rows"][0]["cycle"],1)
            status = bench.stream_cycles(path,assembly,3,resume=True,**kw)
            self.assertEqual(assembly,original)
            self.assertEqual(status["steps"],len(expected))
            self.assertEqual(bench.rolling(path,3),bench.rolling(root+"/full",3))
            log = bench._open_series(path,"bench_stream",
                dict(assembly=assembly,cycles=3,seating_steps=1),"synthetic","v1",True)
            for i,row in enumerate(expected):
                self.assertEqual(log.read(i),row)

    def test_online_gates(self):
        from tempfile import TemporaryDirectory
        from os_physics import posts
        job = dict(posts.periodic(), cycles=6, max_extensions=0, missing_s=[3601])
        monitor = {k: job[k] for k in ("near", "far", "detector", "phase_check", "missing_s")}
        args = dict(assembly=job["assembly"], cycles=6, monitor=monitor,
                    revision="online", source="synthetic")
        expected = bench.solve(**job)["periodic"]
        with TemporaryDirectory() as root:
            path = root+"/run"
            first = bench.stream_cycles(path, through=2, **args)
            self.assertEqual(first["latest"], expected["rows"][1])
            stop = bench.stream_cycles(path, resume=True, stop_on_confirmation=True, **args)
            self.assertEqual(stop["completed"], 5)
            self.assertEqual(stop["latest"], expected["rows"][4])
            last = bench.stream_cycles(path, resume=True, **args)
            self.assertEqual(last["latest"], expected["rows"][5])
            self.assertFalse(last["latest"]["repeatable"])
            self.assertEqual(last["first_confirmed_cycle"], 5)
            with patch.object(surface_contact, "_advance", side_effect=AssertionError):
                self.assertEqual(bench.stream_cycles(path, resume=True,
                                 stop_on_confirmation=True, **args), last)

    def test_gate_checkpoint(self):
        from tempfile import TemporaryDirectory
        from pathlib import Path
        from os_physics import posts, field_store
        job = dict(posts.periodic(), cycles=6, max_extensions=0, missing_s=[3601])
        monitor = {k:job[k] for k in ("near","far","detector","phase_check","missing_s")}
        args = dict(assembly=job["assembly"],cycles=6,monitor=monitor,checkpoint=True,
                    revision="checkpoint",source="synthetic")
        with TemporaryDirectory() as root:
            path = Path(root)/"run"
            first = bench.stream_cycles(path,through=3,**args)
            args["resume"] = True
            read = field_store._read_step
            def recent(step,key):
                self.assertGreaterEqual(int(step.name[5:]),first["steps"]-len(job["assembly"]["stages"]))
                return read(step,key)
            with patch.object(field_store,"_read_step",recent), patch.object(
                    Path,"glob",side_effect=AssertionError("history enumeration")):
                stop = bench.stream_cycles(path,stop_on_confirmation=True,**args)
                self.assertEqual(stop["completed"],5)
                self.assertEqual(stop,bench.stream_cycles(path,stop_on_confirmation=True,**args))
                with patch.object(bench,"_save_cycle",side_effect=KeyboardInterrupt), self.assertRaises(KeyboardInterrupt):
                    bench.stream_cycles(path,**args)
                with patch.object(surface_contact,"_advance",side_effect=AssertionError):
                    last = bench.stream_cycles(path,**args)
            self.assertEqual(last["first_confirmed_cycle"],5)
            self.assertFalse(last["latest"]["repeatable"])
            self.assertEqual(last,bench.stream_cycles(path,**dict(args,checkpoint=False)))
            file = path/"cycle-1.json"
            file.write_text(file.read_text().replace("confirmed_pairs","broken"))
            with self.assertRaisesRegex(ValueError,"checkpoint checksum"):
                bench.stream_cycles(path,**args)
