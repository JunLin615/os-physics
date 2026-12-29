import json
from pathlib import Path
from unittest import TestCase

import numpy as np

from os_physics import solve


def example(name):
    return json.loads((Path(__file__).parents[1]/f"examples/{name}.json").read_text())


class ElasticStop(TestCase):
    def test_angled_bar(self):
        for order in (1,2):
            for gap,dt in ((1e-6,10),(1e-6,2),(0,-10),(None,-10),(None,10)):
                case = dict(example("stop"),order=order)
                case["thermal"]["fixed_K"] = dict(left=300+dt,right=300+dt)
                stop = case["anchors"]["right"]["stop"]
                if gap is None:
                    del stop["gap_m"]
                else:
                    stop["gap_m"] = gap
                result = solve(case)
                right = result["anchors"]["right"]
                support = right["stop_resultant"]
                # Compliance seen in the normal direction is nx^2 L/(EA).
                free = .6*2e-5*dt*.02
                closure = free if gap is None else max(0.,free-gap)
                force = -closure/(1/5e8+.6**2/3.5e8)
                vector = np.array([.6,.8,0])*force
                np.testing.assert_allclose(support["force_N"],vector,atol=1e-8)
                np.testing.assert_allclose(support["moment_Nm"],
                                           np.cross([.02,.005,.005],vector),atol=1e-10)
                self.assertAlmostEqual(right["reaction_N"][1],-vector[1])
                self.assertAlmostEqual(support["work_on_solid_J"],-force**2/1e9,places=13)
                self.assertLess(result["fields"]["structure"]["residual_N"],1e-8)

    def test_partial_strip(self):
        # Prescribe u_x = 1e-3 y across a face split at y = 5 mm.
        model = solve(example("stop"))["case"]["structure"]
        model["stops"][0].update(normal=[1,0,0],gap_m=5e-6)
        model["fixed"] = []
        model["prescribed_m"] = [[3*i+j,v] for i,(_,y,_) in enumerate(model["nodes_m"])
                                 for j,v in enumerate([y*.001,0,0])]
        for order in (1,2):
            result = solve(dict(model,kind="solid",order=order))
            r = result["stop_resultants"][0]
            force = -.5*5e-5*5e12*5e-6
            self.assertAlmostEqual(r["active_area_m2"],5e-5)
            self.assertAlmostEqual(r["normal_force_N"],force)
            self.assertAlmostEqual(r["moment_Nm"][2],-force*(.005+.005*2/3))
            self.assertAlmostEqual(r["energy_J"],-force*5e-6/3,places=13)
            reactions = result["reaction_N"]+result.get("mid_reaction_N",[])
            np.testing.assert_allclose(np.sum(reactions,axis=0),[-force,0,0],atol=1e-8)

    def test_invalid(self):
        for change in (dict(normal=[0,0,0]),dict(gap_m=-1),dict(stiffness_N_m3=0)):
            case = example("stop")
            case["anchors"]["right"]["stop"].update(change)
            with self.assertRaisesRegex(ValueError,"stop"):
                solve(case)
        model = solve(example("stop"))["case"]["structure"]
        with self.assertRaisesRegex(ValueError,"exterior"):
            solve(dict(model,kind="solid",stops=model["stops"]*2))
        with self.assertRaisesRegex(ValueError,"rigid"):
            solve(dict(model,kind="solid",fixed=[],prescribed_m=[]))

    def test_bilateral_offset(self):
        for order in (1,2):
            for rest in (-1e-6, 1e-6):
                case = dict(example("stop"), order=order)
                stop = case["anchors"]["right"]["stop"]
                del stop["gap_m"]
                stop["rest_m"] = rest
                case["thermal"]["fixed_K"] = dict(left=300., right=300.)
                fields = solve(case)["fields"]["structure"]
                r = fields["stop_resultants"][0]
                force = rest/(1/5e8+.6**2/3.5e8)
                self.assertAlmostEqual(r["normal_force_N"], force)
                self.assertFalse(r["unilateral"])
                self.assertAlmostEqual(r["initial_energy_J"], .5*5e8*rest**2, places=14)
                self.assertAlmostEqual(r["energy_J"], force**2/1e9, places=14)
                self.assertAlmostEqual(r["work_on_solid_J"], r["initial_energy_J"]-r["energy_J"],
                                       places=14)
                self.assertLess(abs(fields["elastic_energy"]["virtual_work_J"]["imbalance"]), 1e-13)

    def test_invalid_rest(self):
        case = example("stop")
        stop = case["anchors"]["right"]["stop"]
        stop["rest_m"] = 0.
        with self.assertRaisesRegex(ValueError, "rest_m"):
            solve(case)
        del stop["gap_m"]
        for value in (True, None, float("nan")):
            stop["rest_m"] = value
            with self.assertRaises(ValueError):
                solve(case)
