import json
from pathlib import Path
from unittest import TestCase

import numpy as np

from benchmarks.stop_cycle import cycle
from os_physics import solve


class AnchorForces(TestCase):
    def test_overlapping(self):
        case = json.loads((Path(__file__).parents[1]/"examples/parts.json").read_text())
        case["anchors"]["duplicate"] = case["anchors"]["support"].copy()
        for order in (1,2):
            out = solve(dict(case,order=order))["cartesian"]
            self.assertEqual(len(out["groups"]),1)
            self.assertEqual(out["groups"][0]["anchors"],["duplicate","support"])
            np.testing.assert_allclose(out["force_N"],[-10,0,0],atol=1e-10)
            np.testing.assert_allclose(out["moment_Nm"],[0,-.05,.05],atol=1e-11)

    def test_implicit(self):
        case = json.loads((Path(__file__).parents[1]/"examples/parts.json").read_text())
        case["anchors"]["pull"]["fixed_axes"] = [0]
        case["anchors"]["probe"]["fixed_axes"] = [2]
        case["anchors"]["extra"] = dict(part="tip",point_m=[.02,.01,0],fixed_axes=[2])
        out = solve(dict(case,order=2))["cartesian"]
        orphan, = [g for g in out["groups"] if not g["anchors"]]
        self.assertEqual(orphan["dofs"],1)
        self.assertEqual(orphan["implicit_edge_axes"][0][1],2)

    def test_guide_and_stop(self):
        for name in ("roller","stop"):
            case = cycle(.25,-.25)
            if name == "roller":
                stop = case["anchors"]["right"].pop("stop")
                case["anchors"]["right"]["roller"] = dict(normal=stop["normal"])
            result = solve(case)
            for a,b in zip(result["cartesian"]["history"],result["anchors"]["right"][name+"_history"]):
                for key in ("force_N","moment_Nm"):
                    np.testing.assert_allclose(np.add(a[key],b[key]),0,atol=1e-8)

    def test_independent_feet(self):
        case = json.loads((Path(__file__).parents[1]/"examples/parts.json").read_text())
        case["order"] = 2
        case["anchors"]["probe"]["displacement_m"] = [1e-6,None,None]
        case["anchors"]["extra"] = dict(part="tip",point_m=[.02,.01,0],fixed_axes=[0])
        before = solve(case)
        after = solve(dict(case,named_midpoints=True))
        edge = sorted(after["anchors"][key]["nodes"][0] for key in ("probe","extra"))
        mid = after["fields"]["mid_edges"].index(edge)
        self.assertEqual(before["fields"]["mid_displacement_m"][mid][0],.5e-6)
        self.assertGreater(abs(after["fields"]["mid_displacement_m"][mid][0]-.5e-6),1e-8)
        self.assertLess(abs(after["fields"]["mid_reaction_N"][mid][0]),1e-9)
        self.assertTrue(all(g["anchors"] for g in after["cartesian"]["groups"]))
        self.assertEqual(solve(after["case"])["mid_displacement_m"],after["fields"]["mid_displacement_m"])
        with self.assertRaisesRegex(ValueError,"midpoint_axes"):
            solve(dict(after["case"],midpoint_axes=[[*edge,2]]))
