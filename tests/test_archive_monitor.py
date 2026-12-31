import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np

from os_physics import archive_monitor, bench, field_store, ray_monitor


class Monitor(unittest.TestCase):
    def setUp(self):
        work = TemporaryDirectory()
        self.addCleanup(work.cleanup)
        self.path = Path(work.name)
        j = bench.example()
        case = j["assembly"]
        case["stages"] = case["stages"][:4]
        case["thermal"]["times_s"] = [0,1,3,6,11]
        self.mount = self.path/"mount"
        field_store.stream(self.mount,case,analysis="import_contact",source="synthetic",revision="1")
        self.job = dict(near=j["near"],far=j["far"],detector=j["detector"],windows_s=[[1,11]])
        self.job.update(translation=self.channel("m",[[0,0,0]]*2),
                        rotation=self.channel("rad",[[0,0,0]]*2))

    def channel(self, unit, values):
        path = self.path/(unit+".jsonl")
        with path.open("w") as stream:
            print(json.dumps(dict(frame="mount",source="synthetic",revision="1",
                                  fields=dict(base=dict(unit=unit,site="foot")))),file=stream)
            for t,v in zip(np.linspace(-1,9,len(values)),values):
                print(json.dumps(dict(time_s=t,base=v)),file=stream)
        return dict(path=str(path),unit=unit,field="base",site="foot",offset_s=2)

    def test_original(self):
        faces = field_store.observe(self.mount)
        ref = ray_monitor.solve(**self.job["detector"],near=faces["optic"],far=faces["reference"],
                                exposures=[dict(near_s=[1,11],far_s=[1,11])])["exposures"][0]
        r = archive_monitor.expose(self.mount,**self.job)["exposures"][0]
        for key in ("reading_rad","shape_contribution_rad","rigid_reading_rad"):
            np.testing.assert_allclose(r[key],ref[key],atol=1e-14)
        self.assertGreater(np.linalg.norm(r["mean_shear_Pa"]),0)

    def test_known_spin(self):
        self.job["rotation"] = self.channel("rad",[[0,0,x] for x in (0,1e-5,1e-5,0)])
        r = archive_monitor.expose(self.mount,**self.job)["exposures"][0]
        self.assertEqual(len(r["knots_s"]),6)
        np.testing.assert_allclose(r["base_reading_rad"],[-2e-5/3,0],atol=1e-14)
        np.testing.assert_allclose(np.sum([r[k] for k in
            ("base_reading_rad","mount_rigid_rad","shape_contribution_rad")],axis=0),r["reading_rad"])

    def test_unresolved(self):
        self.job["rotation"] = self.channel("rad",[[0,0,0],None,[0,0,0]])
        pair = dict(a=dict(path=self.mount),b=dict(path=self.mount))
        result = archive_monitor.compare(draws=[dict(probability=1,designs=pair,base={})],
                                         **self.job,reference_index=0,limit_rad=0)
        self.assertEqual(result["risk"]["a"],[0,1])
        with self.assertRaises(ValueError):
            archive_monitor.expose(self.mount,**dict(self.job,rotation=self.job["translation"]))

    def test_separate_measurement_clocks(self):
        def side(name, unit, values):
            path = self.path/(name+".jsonl")
            with path.open("w") as stream:
                print(json.dumps(dict(frame="mount",source="synthetic",revision="1",
                                      fields=dict(reading=dict(unit=unit,site=name[0])))),file=stream)
                for t,v in zip(np.linspace(0,10,len(values)),values):
                    print(json.dumps(dict(time_s=t,reading=v)),file=stream)
            return dict(path=str(path),unit=unit,field="reading",site=name[0],offset_s=1)
        data = dict(near=dict(shift=side("nx","m",[[0,0],[0,0]]), current=side("na","A",[1,1])),
                    far=dict(shift=side("fx","m",[[0,0],[1e-6,0]]),
                             current=side("fa","A",[0,.5,1])))
        r = archive_monitor.expose(self.mount,**self.job,observed=data)
        g = r["exposures"][0]["observed"]
        self.assertEqual(r["validation"]["paired"],1)
        self.assertEqual(g["far"]["charge_C"],5)
        np.testing.assert_allclose(g["reading_rad"],[np.arctan(2e-4/3),0])
        data["near"]["shift"] = side("nx","m",[[0,0],None,[0,0]])
        r = archive_monitor.expose(self.mount,**self.job,observed=data)
        self.assertIsNone(r["validation"]["rms_rad"])
        self.assertIsNotNone(r["exposures"][0]["reading_rad"])

    def test_dwell(self):
        self.job["windows_s"] = [[1,3],[3,6],[6,11]]
        pair = dict(a=dict(path=self.mount),b=dict(path=self.mount,max_gap_s=4))
        r = archive_monitor.compare(draws=[dict(probability=1,designs=pair,base={})],
                                    **self.job,limit_rad=1,dwell_s=6)
        a,b = r["draws"][0]["designs"].values()
        self.assertEqual(a["settling"]["confirmed_s"],1)
        self.assertEqual(b["settling"]["possible_s"],1)
        self.assertIsNone(b["settling"]["confirmed_s"])

    def test_overlapping(self):
        self.job["windows_s"] = [[1,11],[2,8],[3,6]]
        r = archive_monitor.expose(self.mount,**self.job,keep_knots=False)
        self.assertEqual([g["knot_count"] for g in r["exposures"]],[4,4,2])
        for g in r["exposures"]:
            self.assertNotIn("knots_s",g)
            single = archive_monitor.expose(self.mount,**dict(self.job,windows_s=[g["window_s"]]))
            ref = single["exposures"][0]
            for key in ("reading_rad","mean_shear_Pa","planes","near","far"):
                self.assertEqual(g[key],ref[key])

    def test_between_shutters(self):
        from os_physics.experiment_posterior import predict
        self.job["rotation"] = self.channel("rad",[[0,0,x] for x in (0,1e-4,0)])
        self.job["windows_s"] = [[1,1.1],[10.9,11]]
        pair = dict(a=dict(path=self.mount),b=dict(path=self.mount))
        report = archive_monitor.compare(draws=[dict(probability=1,designs=pair)],
                    **self.job,limit_rad=5e-5,trajectory=True,reference_index=0)
        design = report["draws"][0]["designs"]["a"]
        self.assertIn(6,design["trajectory"]["times_s"])
        self.assertFalse(design["failed"])
        row = dict(experiment="run",design="a",window=0)
        path = dict(name="a",experiment="run",design="a",dwell_s=1,factors_rad={},
                    continuous=dict(archive_factors_rad=dict(one={})))
        job = dict(experiments=dict(run=dict(results=dict(mesh=report))),
                   scenarios=[dict(id="one",probability=1,choices=dict(run=["mesh",0]))],
                   source="synthetic",observations=[dict(row,delta_rad=[0,0])],targets=[row],
                   noise_rad2=np.eye(2).tolist(),paths=dict(series=[path],count=2,seed=1))
        result = predict(**job)["paths"]["series"]["a"]
        self.assertEqual(result["continuous"]["estimates"]["any_failure"]["mean"],1)
        design["trajectory"]["complete"] = False
        with self.assertRaisesRegex(ValueError,"complete archived"):
            predict(**job)

    def test_gap_between_windows(self):
        self.job["rotation"] = self.channel("rad",[[0,0,0]]*2+[None]+[[0,0,0]]*2)
        self.job["windows_s"] = [[1,2],[10,11]]
        pair = dict(a=dict(path=self.mount),b=dict(path=self.mount))
        report = archive_monitor.compare(draws=[dict(probability=1,designs=pair)],
                    **self.job,limit_rad=1,trajectory="bounds",reference_index=0)
        trace = report["draws"][0]["designs"]["a"]["trajectory"]
        self.assertFalse(trace["complete"])
        self.assertTrue(trace["bounded"])
        self.assertEqual(len(trace["delta_rad"]),len(trace["times_s"]))
        self.assertEqual(np.diff(trace["times_s"])[~np.array(trace["known"])].tolist(),[5.])

    def test_stream_clocks(self):
        from hashlib import sha256
        from os_physics.experiment_posterior import _disk_intervals
        self.job["rotation"] = self.channel("rad",[[0,0,x] for x in (0,1e-5,1e-5,0)])
        job = dict(self.job,trajectory="bounds",windows_s=[[1,3],[9,11]],reference_index=0,
                   limit_rad=1e-6,draws=[dict(probability=1,physical_id="part-a",
                   designs=dict(A=dict(path=self.mount),B=dict(path=self.mount)))])
        def run(folder):
            return archive_monitor.compare(**job,_spool=folder)["draws"][0]["designs"]["A"]["trajectory"]
        memory,disk = run(None),run(self.path)
        rows = [json.loads(s) for s in Path(disk["jsonl"]).read_text().splitlines()]
        self.assertEqual(memory["times_s"],[r["time_s"] for r in rows])
        self.assertEqual(memory["reading_rad"],[r["reading_rad"] for r in rows])
        self.assertEqual(memory["known"],[r["known_from_previous"] for r in rows[1:]])
        coeff = [[i*1e-6,0] for i in range(len(rows))]
        path = self.path/"coeff.jsonl"
        path.write_text("".join(json.dumps(dict(time_s=r["time_s"],coefficient_rad=v))+"\n"
                                for r,v in zip(rows,coeff)))
        def evaluate(values):
            data = dict(disk,factors_rad=["bias"],archive_coefficients=dict(bias=values))
            return _disk_intervals(data,["bias"],np.array([[1.],[2.]]),[0.],1e-6,False)[1]
        external = dict(jsonl=str(path),sha256=sha256(path.read_bytes()).hexdigest())
        np.testing.assert_array_equal(evaluate(coeff),evaluate(external))
        with self.assertRaisesRegex(ValueError,"SHA256"):
            evaluate(dict(external,sha256="0"*64))
        with self.assertRaisesRegex(ValueError,"per archive knot"):
            evaluate(coeff[:-1])

    def test_clock_gap(self):
        self.job["rotation"] = self.channel("rad",[[0,0,0]]*2+[None]+[[0,0,0]]*2)
        rows = []
        result = archive_monitor.expose(self.mount,**self.job,trajectory="bounds",
            keep_knots=False,knot_sink=lambda *args: rows.append(args))
        self.assertFalse(result["trajectory"]["complete"])
        self.assertEqual([r[0] for r in rows if not r[2]],[8.5])

    def test_split_base_and_weak_signal(self):
        # Two adjoining archives have distinct one-sided poses at t=6.
        first = self.channel("rad",[[0,0,0]]*2)
        parts = []
        header = Path(first["path"]).read_text().splitlines()[0]
        for i in range(2):
            p = self.path/f"part-{i}.jsonl"
            p.write_text(header+"\n"+"".join(json.dumps(dict(time_s=t,base=[0,0,i*1e-5]))
                         +"\n" for t in (1+5*i,6+5*i)))
            parts.append(dict(path=str(p)))
        self.job["rotation"] = dict(parts=parts,unit="rad",field="base",site="foot")
        self.job.update(trajectory="bounds",identity_paths=dict(h=["thermal","baths",0,"conductance_W_m2K"]))
        r = archive_monitor.expose(self.mount,**self.job)
        gate = r["exposures"][0]
        self.assertEqual(gate["base_jumps_s"],[6])
        self.assertEqual(gate["knots_s"],[1,3,6,6,11])
        np.testing.assert_allclose(gate["base_reading_rad"],[-5e-6,0],atol=1e-14)
        self.assertGreater(r["identity_inputs"]["h"]["value"],0)
        self.job["translation"] = self.channel("m",[[0,0,0],[0,.1,0],[0,0,0]])
        mem = archive_monitor.expose(self.mount,**self.job)["trajectory"]
        rows = []
        archive_monitor.expose(self.mount,**self.job,knot_sink=lambda *args:rows.append(args))
        self.assertEqual(mem["reading_rad"],[v for t,v,k in rows])
        self.assertEqual(mem["known"],[k for t,v,k in rows[1:]])
        self.assertIsNone(rows[2][1])
        self.assertEqual(mem["known"][-3:],[False,True,False])

    def test_missing_trajectory_edges(self):
        pair = dict(A=dict(path=self.mount),B=dict(path=self.mount))
        for windows in ([[0,.5],[1,3],[11,12]],[[12,13],[14,15]]):
            job = dict(self.job,windows_s=windows,trajectory="bounds",limit_rad=1,
                       draws=[dict(probability=1,designs=pair)])
            def run(path):
                return archive_monitor.compare(**job,_spool=path)["draws"][0]["designs"]["A"]
            memory,disk = run(None),run(self.path)
            trace = memory["trajectory"]
            rows = [json.loads(r) for r in Path(disk["trajectory"]["jsonl"]).read_text().splitlines()]
            self.assertFalse(trace["complete"])
            self.assertFalse(disk["trajectory"]["complete"])
            self.assertEqual(trace["times_s"],[r["time_s"] for r in rows])
            self.assertEqual(trace["reading_rad"],[r["reading_rad"] for r in rows])
            self.assertEqual(trace["known"],[r["known_from_previous"] for r in rows[1:]])
            for i in (0,-1):
                self.assertEqual(trace["times_s"][i],windows[i][i])
                self.assertIsNone(trace["delta_rad"][i])
                self.assertFalse(trace["known"][i])
            if len(windows)==3:
                self.assertTrue(memory["exposures"][1]["complete"])
                self.assertTrue(any(trace["known"]))
            else:
                self.assertEqual(trace["known"],[False])

    def test_separate_missing_reference_from_absolute(self):
        from test_experiment_posterior import job
        from os_physics.experiment_posterior import predict
        pair = dict(A=dict(path=self.mount),B=dict(path=self.mount))
        params = dict(self.job,windows_s=[[0,.5],[1,3],[3,11]],reference_index=0,
                      trajectory="bounds",limit_rad=1,
                      draws=[dict(probability=1,designs=pair)])
        data = job()
        for row in data["scenarios"]:
            row["choices"]["c"] = ["mesh",0]
        base = dict(experiment="c",design="A",dwell_s=1,factors_rad={},
                    continuous=dict(archive_factors_rad={"ab":{},"ba":{}}))
        data["paths"] = dict(seed=1,count=16,series=[
            dict(base,name="relative"),dict(base,name="absolute",absolute_target_rad=[0,0])])
        outputs = []
        for spool in (None,self.path):
            study = archive_monitor.compare(**params,_spool=spool)
            data["experiments"]["c"] = dict(results=dict(mesh=study))
            outputs.append(predict(**data)["paths"]["series"])
        self.assertEqual(*outputs)
        rel,absolute = (outputs[0][k] for k in ("relative","absolute"))
        np.testing.assert_allclose(rel["window_risk"]["probability"],[[0,1]]*3)
        np.testing.assert_allclose(absolute["window_risk"]["probability"],[[0,1],[0,0],[0,0]])
        for result,upper in ((rel,11),(absolute,1)):
            bounds = result["continuous"]["bounds"]
            self.assertAlmostEqual(bounds["lower"]["outside_s"]["mean"],0)
            self.assertAlmostEqual(bounds["upper"]["outside_s"]["mean"],upper)
