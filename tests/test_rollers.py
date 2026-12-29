import json
from pathlib import Path
from unittest import TestCase
import numpy as np
from os_physics import solve


class Roller(TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"examples/solid.json").read_text())
        self.case.update(delta_K=None, fixed=[0,1,2,4,5,7,8], loads_N=[[0,0,0]]*3+[[1.,2.,3.]])

    def test_rotated(self):
        q = np.array([[.6,-.8,0],[.8,.6,0],[0,0,1.]])
        for order in (1,2):
            case = dict(self.case,order=order,fixed=[2,5,8])
            # Include the same edges as the Cartesian prescribed case.
            case["rollers"] = [dict(vertices=[0,3],normal=q[:,0].tolist()),
                               dict(vertices=[0,1,2,3],normal=q[:,1].tolist())]
            base = solve(dict(self.case,order=order,fixed=self.case["fixed"]+[9,10]))
            for key in ("nodes_m","loads_N"):
                case[key] = (np.asarray(case[key]) @ q.T).tolist()
            result = solve(case)
            self.assertLess(result["residual_N"],1e-10)
            for prefix in (["","mid_"] if order==2 else [""]):
                for key in ("reaction_N","displacement_m"):
                    np.testing.assert_allclose(result[prefix+key],np.array(base[prefix+key])@q.T,
                                               atol=1e-12 if key=="reaction_N" else 1e-17)

    def test_motion(self):
        case = json.loads((Path(__file__).parents[1]/"examples/roller.json").read_text())
        result = solve(case)
        self.assertAlmostEqual(np.dot(result["displacement_m"][3],[.6,.8,0]),1e-6,places=16)
        self.assertAlmostEqual(np.dot(result["reaction_N"][3],[-.8,.6,0]),0,places=10)
        forces = np.add(result["reaction_N"],case["loads_N"])
        np.testing.assert_allclose(forces.sum(axis=0),0,atol=1e-10)
        np.testing.assert_allclose(np.cross(case["nodes_m"],forces).sum(axis=0),0,atol=1e-12)
        with self.assertRaisesRegex(ValueError,"dependent"):
            solve(dict(case,rollers=case["rollers"]*2))
        with self.assertRaisesRegex(ValueError,"roller"):
            solve(dict(case,rollers=[dict(vertices=[4],normal=[1,0,0])]))
