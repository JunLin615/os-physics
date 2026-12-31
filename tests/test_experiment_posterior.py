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
