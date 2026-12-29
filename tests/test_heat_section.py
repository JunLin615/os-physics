import json
from pathlib import Path
import unittest

from os_physics import solve


def example(name):
    return json.loads((Path(__file__).parents[1]/f"examples/{name}.json").read_text())


class Section(unittest.TestCase):
    def test_axial_and_oblique_reversals(self):
        model = example("directional")
        # The zero crosses triangle interiors, not just edges.
        model["parts"]["block"]["shape"] = [2,2,3]
        model["thermal"]["heat_sections"]["diagonal"] = dict(
            origin_m=[.01,0,0],normal=[2,2,0],side="plus",tolerance_m=1e-12)
        out = solve(model)["fields"]["heat_sections"]
        self.assertAlmostEqual(out["down"]["net_W"],.4)
        for key, area, power in (("cross",.0002,.1),("diagonal",.0002*2**.5,.05)):
            self.assertAlmostEqual(out[key]["area_m2"],area)
            self.assertAlmostEqual(out[key]["forward_W"],power)
            self.assertAlmostEqual(out[key]["reverse_W"],power)
            self.assertAlmostEqual(out[key]["net_W"],0)

    def test_select_one_trace(self):
        m = example("directional")
        t = m["thermal"]
        t["heat_sections"]["other"] = dict(t["heat_sections"]["down"],side="minus")
        out = solve(m)["fields"]["heat_sections"]
        for key in ("down","other"):
            self.assertAlmostEqual(out[key]["area_m2"],.0001)
            self.assertAlmostEqual(out[key]["net_W"],.4)
            self.assertAlmostEqual(out[key]["nodal_cut_W"],.4)
            self.assertAlmostEqual(out[key]["section_minus_nodal_W"],0.)
        t["heat_sections"]["down"]["origin_m"] = [0,0,0]
        with self.assertRaisesRegex(ValueError,"no heat section area"):
            solve(m)

    def test_pulse_inside_tetrahedron(self):
        m = example("assembly-pulse")
        m.update(snapshot_indices=[0,1,2],heat_sections=dict(
            cut=dict(origin_m=[.0005,0,0],normal=[1,0,0],side="plus")))
        r = solve(m)
        initial, hot, end = [s["heat_sections"]["cut"] for s in r["snapshots"]]
        self.assertAlmostEqual(initial["net_W"],0)
        self.assertAlmostEqual(hot["reverse_W"],100*22.5/.001*.0005**2/2)
        # Node 1 receives 0.75 W and stores half of that in the first step.
        self.assertAlmostEqual(hot["nodal_cut_W"],-.375)
        self.assertAlmostEqual(hot["section_minus_nodal_W"],.09375)
        self.assertEqual(end,r["heat_sections"]["cut"])

    def test_boundary_trace_at_a_thermostat(self):
        m = example("assembly-pulse")
        m.update(fixed_K={"0":300,"1":[300,310,310],"2":300,"3":300})
        m["heat_sections"] = dict(cut=dict(origin_m=[0,0,0],normal=[1,0,0],side="plus"))
        section = solve(m)["heat_sections"]["cut"]
        self.assertAlmostEqual(section["nodal_cut_W"],-10/60)
        self.assertAlmostEqual(section["net_W"],-.5)
