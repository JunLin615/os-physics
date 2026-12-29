import json
from pathlib import Path
import unittest
from os_physics import solve


class Straps(unittest.TestCase):
    def setUp(self):
        self.request = json.loads((Path(__file__).parents[1]/"examples/strap.json").read_text())

    def test_link(self):
        out = solve(self.request)
        self.assertAlmostEqual(out["fields"]["strap_W"]["foil"], 1.)
        self.assertAlmostEqual(out["anchors"]["a"]["mean_temperature_K"],310)
        self.assertAlmostEqual(out["anchors"]["b"]["mean_temperature_K"],300)
        case = out["case"]
        case["thermal_straps"]["foil"].update(a=case["thermal_straps"]["foil"]["b"],
                                              b=case["thermal_straps"]["foil"]["a"])
        self.assertAlmostEqual(solve(case)["strap_W"]["foil"], -1.)

    def test_transient_and_cut(self):
        case = solve(self.request)["case"]
        n = len(case["structure"]["nodes_m"])
        case.update(initial_K=[300]*n, times_s=[0,1,2], capacity_J_m3K=[1e6],
                    snapshot_indices=[0,1,2], heat_sections=dict(
                        across=dict(origin_m=[0,.005,0], normal=[0,1,0], side="plus")))
        case["fixed_K"] = {i: [300,v,v] for i,v in case["fixed_K"].items()}
        out = solve(case)
        # Each cube stores half of its 1 J/K on the free end.
        gap = 0
        for i, step in enumerate(out["intervals"]):
            gap = (.5*gap+.1*30)/(.5+.1+2*.1)
            self.assertAlmostEqual(step["strap_J"]["foil"], .1*gap)
            self.assertAlmostEqual(step["imbalance_J"], 0)
        self.assertAlmostEqual(out["strap_W"]["foil"], .1*gap)
        case["thermal_straps"]["foil"]["b"] = case["isothermal_groups"][1][-1]
        changed = solve(case)
        one = out["heat_sections"]["across"]
        two = changed["heat_sections"]["across"]
        self.assertAlmostEqual(one["bulk_and_links_W"], two["bulk_and_links_W"])
        self.assertAlmostEqual(abs(two["strap_cut_W"]["foil"]), .1*gap)
        self.assertAlmostEqual(one["strap_cut_W"]["foil"], 0)

    def test_reject(self):
        t = self.request["thermal"]
        t["thermal_straps"]["foil"]["conductance_W_K"] = -1
        with self.assertRaisesRegex(ValueError, "conductance"):
            solve(self.request)
        del t["isothermal_groups"]
        with self.assertRaisesRegex(ValueError, "port"):
            solve(self.request)
