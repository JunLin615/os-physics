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
