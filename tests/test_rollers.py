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

    def test_heated_guide(self):
        case = json.loads((Path(__file__).parents[1]/"examples/guided.json").read_text())
        for order in (1,2):
            result = solve(dict(case,order=order))
            right = result["anchors"]["right"]
            guide = right["roller_resultant"]
            # nu=0, axial force is -E alpha deltaT A. The guide takes the
            # entire axial load while a Cartesian stop balances its y load.
            force = -70e9*2e-5*10*1e-4
            self.assertAlmostEqual(guide["normal_force_N"],force/.6)
            np.testing.assert_allclose(guide["force_N"],[force,force*4/3,0])
            self.assertAlmostEqual(right["reaction_N"][1],-force*4/3)
            # y restraint distorts nodal x forces. Rebuild moment from x
            # reaction at each right-face node, without a centroid assumption.
            fields = result["fields"]["structure"]
            points = np.array(result["case"]["structure"]["nodes_m"])
            reactions = np.array(fields["reaction_N"])
            if order == 2:
                points = np.vstack((points,points[fields["mid_edges"]].mean(axis=1)))
                reactions = np.vstack((reactions,fields["mid_reaction_N"]))
            face = np.isclose(points[:,0],.02)
            guide_load = reactions[face,:1]*[1,4/3,0]
            expected = np.cross(points[face],guide_load).sum(axis=0)
            np.testing.assert_allclose(guide["moment_Nm"],expected,atol=1e-10)

    def test_intersecting_guides(self):
        case = dict(self.case,rollers=[dict(vertices=[3],normal=axis)
                                      for axis in ([3,4,0],[1,0,0])])
        r = solve(case)
        combined = np.sum([row["force_N"] for row in r["roller_resultants"]],axis=0)
        np.testing.assert_allclose(combined,r["reaction_N"][3],atol=1e-12)
        np.testing.assert_allclose(r["cartesian_reaction_N"][3],0,atol=1e-12)
