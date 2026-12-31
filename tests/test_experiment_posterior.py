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

    def test_continuous(self):
        data = job()
        def cases(times,values):
            return {s["id"]:dict(times_s=times,delta_rad=[[x,0] for x in values],
                                 factors_rad={}) for s in data["scenarios"]}
        knots = dict(scenarios=cases([0,1,2,3],[0,2,0,0]),comparison=cases([0,3],[0,0]))
        path = dict(name="b",experiment="b",design="B",dwell_s=1.5,
                    factors_rad={},continuous=knots)
        data["paths"] = dict(count=20,seed=2,series=[path])
        c = predict(**data)["paths"]["series"]["b"]["continuous"]
        for key,value in dict(outside_s=1,longest_pass_s=1.5,passing_suffix_s=1.5,
                              any_failure=1,held_anywhere=1,held_through_end=1).items():
            self.assertAlmostEqual(c["estimates"][key]["mean"],value)
        self.assertAlmostEqual(c["comparison_minus_nominal"]["outside_s"]["mean"],-1)
        knots["comparison"]["ab"]["times_s"][-1] = 4
        with self.assertRaisesRegex(ValueError,"span"):
            predict(**data)

    def test_chords(self):
        from os_physics.experiment_posterior import _intervals
        rng = np.random.default_rng(17)
        d = rng.normal(size=(30,5,2))
        times = np.array([0,.3,1,1.5,2])
        q = (np.arange(50000)+.5)/25000
        for sample,(outside,longest,tail) in zip(d,_intervals(times,d,1.)):
            u,v = [np.interp(q,times,x) for x in sample.T]
            good = np.hypot(u,v)<=1
            edges = np.flatnonzero(np.diff(np.r_[False,good,False]))
            runs = np.diff(edges.reshape(-1,2),axis=1)
            ref = [(~good).sum(),runs.max(initial=0),len(q)-edges[-2] if good[-1] else 0]
            np.testing.assert_allclose([outside,longest,tail],np.array(ref)/25000,atol=.0002)

    def test_constant_random_path(self):
        from scipy.special import ndtr
        data = job()
        trace = dict(times_s=[0,2],delta_rad=[[0,0]]*2,factors_rad={"fresh":[[1,0]]*2})
        cases = {s["id"]:trace for s in data["scenarios"]}
        path = dict(name="b",experiment="b",design="B",dwell_s=2,factors_rad={},
                    continuous=dict(scenarios=cases,comparison=cases))
        data["paths"] = dict(count=20000,seed=34,series=[path])
        c = predict(**data)["paths"]["series"]["b"]["continuous"]
        self.assertAlmostEqual(c["estimates"]["outside_s"]["mean"],4*ndtr(-1),delta=.02)
        self.assertEqual(c["comparison_minus_nominal"]["outside_s"]["mc_se"],0)
