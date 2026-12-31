import unittest
import numpy as np

from os_physics.experiment_posterior import predict
from test_mount_posterior import level


def job():
    row = dict(design="A",window=0,factors_rad=dict(model=[1,0],part1=[1,0]))
    return dict(source="synthetic",experiments={k:dict(results=dict(mesh=level(x)))
                                               for k,x in zip("ab",[2,4])},
                observations=[dict(row,experiment="a",delta_rad=[0,0])],
                targets=[dict(row,experiment="a"),
                         dict(row,experiment="b",factors_rad=dict(model=[1,0],part2=[1,0]))],
                noise_rad2=np.eye(2).tolist(),
                scenarios=[dict(id="ab",probability=.25,choices=dict(a=["mesh",0],b=["mesh",1])),
                           dict(id="ba",probability=.75,choices=dict(a=["mesh",1],b=["mesh",0]))])


class Experiments(unittest.TestCase):
    def test_discrepancy(self):
        out = predict(**job())
        odds = np.exp(-2/3)/3
        p = odds/(1+odds)
        self.assertAlmostEqual(out["probabilities"]["ab"],p)
        np.testing.assert_allclose(out["target_mean_rad"],[[2*p/3,0],[4-14*p/3,0]])
        within = np.array([[2,1],[1,2]])-np.outer([2,1],[2,1])/3
        np.testing.assert_allclose(np.array(out["target_covariance_rad2"])[::2,::2],
                                   within+p*(1-p)*np.outer([2,-14],[2,-14])/9)
        self.assertAlmostEqual(out["archive_only"]["b"]["risk"]["A"][0],1-p)

    def test_inputs(self):
        data = job()
        data["scenarios"][0]["choices"].pop("b")
        with self.assertRaisesRegex(ValueError,"pair"):
            predict(**data)


class Trajectory(unittest.TestCase):
    def test_shared_paths(self):
        from scipy.special import ndtr
        data = job()
        for row in data["experiments"]["a"]["results"]["mesh"]["draws"]:
            row["designs"]["A"]["exposures"] = [
                dict(window_s=[i,i+1],delta_rad=[0,0]) for i in range(3)]
        data["observations"][0]["factors_rad"] = {"model":[1,0]}
        data["targets"][0]["factors_rad"] = {"model":[1,0]}
        path = dict(name="a",experiment="a",design="A",dwell_s=2,
                    factors_rad={"model":[[1,0],[1,0],[1,0]]})
        data["paths"] = dict(count=20000,seed=12,series=[path])
        result = predict(**data)["paths"]
        a = result["series"]["a"]
        p = 2*ndtr(-np.sqrt(2))
        self.assertAlmostEqual(result["any_failure"]["probability"][0],p,delta=.01)
        np.testing.assert_allclose(a["window_risk"]["probability"],p,atol=.01)
        np.testing.assert_allclose(a["settled_by_open_s"]["probability"],1-p,atol=.01)
        path["factors_rad"]["model"][0] = [0,1]
        with self.assertRaisesRegex(ValueError,"match path"):
            predict(**data)

    def test_missing_and_gaps(self):
        data = job()
        for row in data["experiments"]["b"]["results"]["mesh"]["draws"]:
            row["designs"]["B"]["exposures"] = [
                dict(window_s=[0,1],delta_rad=[0,0]),dict(window_s=[2,3])]
        path = dict(name="b",experiment="b",design="B",dwell_s=1,factors_rad={})
        data["paths"] = dict(count=10,seed=0,series=[path])
        b = predict(**data)["paths"]["series"]["b"]
        np.testing.assert_allclose(b["risk"]["probability"],[0,1])
        np.testing.assert_allclose(b["settled_by_open_s"]["probability"],[[0,0],[0,1]])
