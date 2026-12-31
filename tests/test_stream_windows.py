from copy import deepcopy
import hashlib
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from os_physics.shutters import schedule, Times
from os_physics.experiment_posterior import predict
from test_experiment_posterior import job


class Streams(unittest.TestCase):
    def test_edges(self):
        with schedule(("[0,1]", "[1,2]", "[3,4]")) as windows:
            self.assertEqual(Times(windows)[:],[0,1,1,2,3,4])
            self.assertEqual(Times(windows,1)[1:],[2,4])
        with self.assertRaises(ValueError), schedule(("[0,1]", "[0,2]")):
            pass

    def test_bounds(self):
        data = job()
        times = [0,1,1,2,3,4]
        values = [[0,0],[2,0],[0,0],None,[0,0],[0,0]]
        known = [True,True,False,False,True]
        coeff = [[.1,0]]*6
        case = dict(times_s=times,delta_rad=values,known=known,factors_rad=dict(model=coeff))
        cases = dict(ab=case,ba=case)
        path = dict(name="b",experiment="b",design="B",dwell_s=1.5,
                    factors_rad={},continuous=dict(scenarios=cases))
        data["paths"] = dict(count=20,seed=2,series=[path])
        expected = predict(**data)
        with TemporaryDirectory() as root:
            file = Path(root)/"knots"
            file.write_text("".join(json.dumps(dict(time_s=t,delta_rad=v,known_from_previous=k,
                            factors_rad=dict(model=f)))+"\n"
                            for t,v,k,f in zip(times,values,[True]+known,coeff)))
            spec = dict(jsonl=str(file),sha256=hashlib.sha256(file.read_bytes()).hexdigest(),
                        factors_rad=["model"])
            cases.update(ab=spec,ba=spec)
            self.assertEqual(predict(**data),expected)
            file.write_text(file.read_text()+" ")
            with self.assertRaises(ValueError):
                predict(**data)


class Crossed(unittest.TestCase):
    def test_change(self):
        from test_mount_posterior import level
        data = job()
        data["experiments"]["b"]["results"].update(finer=level(5),short=level(7),both=level(12))
        changes = {k:dict(levels=dict(b=v)) for k,v in
                   zip(("mesh","time","crossed"),("finer","short","both"))}
        r = predict(**data,replay=changes)
        c = r["contrasts"]["mean_rad"]
        p = r["probabilities"]["ba"]
        for key,scale in zip(("mesh_at_base","time_at_base","mesh_at_fine_time",
                             "time_at_fine_mesh","interaction"),(1,3,5,7,4)):
            self.assertAlmostEqual(c[key][1][0],scale*p)
        changes["time"] = changes["mesh"]
        with self.assertRaisesRegex(ValueError,"distinct"):
            predict(**data,replay=changes)

    def test_external_poses(self):
        from os_physics.shutters import pose_schedule, PoseTimes
        from os_physics.port_history import _pose
        from bisect import bisect_right
        poses = [dict(time_s=t,center_uv_mm=[t,0],rotation_rad=[0,0,t]) for t in (0,.5,1)]
        with pose_schedule(map(json.dumps,poses)) as disk:
            self.assertEqual(bisect_right(PoseTimes(disk),.5),2)
            self.assertEqual(_pose(dict(poses=disk,distance_m=1),1,.7),
                             _pose(dict(poses=poses,distance_m=1),1,.7))
        with self.assertRaises(ValueError), pose_schedule(map(json.dumps,poses*2)):
            pass

    def test_draw_identity(self):
        data = job()
        a = data["experiments"]["b"]["results"]
        a["other"] = level_copy = deepcopy(a["mesh"])
        for i,row in enumerate(level_copy["draws"]):
            row["physical_id"] = str(i)
        with self.assertRaisesRegex(ValueError,"paired"):
            predict(**data,replay=dict(mesh=dict(levels=dict(b="other"))))

    def test_external_heating(self):
        from os_physics import examples, hot_etalon
        from os_physics.shutters import heat_schedule
        case = examples.load("analysis/hot_etalon")
        steps = case.pop("steps")
        with heat_schedule(map(json.dumps,steps)) as disk:
            job = dict(case,steps=disk)
            page = hot_etalon.advance(job,budget=1)
            self.assertFalse(page["complete"])
            self.assertEqual(hot_etalon.solve(**job),hot_etalon.solve(**case,steps=steps))
        steps[-1] = dict(steps[-1],power_factor=steps[-1].get("power_factor",1)+1)
        with heat_schedule(map(json.dumps,steps)) as disk:
            with self.assertRaisesRegex(ValueError,"changed"):
                hot_etalon.advance(dict(case,steps=disk),budget=1,checkpoint=page["checkpoint"])
        with self.assertRaises(ValueError), heat_schedule(['{"dt_s":1,"power_factor":-1}']):
            pass
