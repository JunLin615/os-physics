import json
from pathlib import Path
import unittest

from os_physics import solve
from os_physics.project import run


class Exchanger(unittest.TestCase):
    def setUp(self):
        self.case = json.loads((Path(__file__).parents[1]/"studies/exchanger.json").read_text())

    def test_equal_rates(self):
        self.case.update(cold_capacity_W_K=1, axial_conduction=False, axial_reference_tolerance=None)
        for n in (1,4,20):
            result = run(dict(self.case,cells=n),"exchanger")
            x = result["ntu"]
            # Equal rates give a constant difference along the opposed streams.
            self.assertAlmostEqual(result["continuous_no_axial_W"],30*x/(1+x))
            self.assertAlmostEqual(result["exchanged_W"],30*x/(1+x+x/n))
            self.assertAlmostEqual(result["imbalance_W"],0)
        near = run(dict(self.case,cold_capacity_W_K=1+1e-12),"exchanger")
        self.assertAlmostEqual(near["continuous_no_axial_W"],30*x/(1+x))

    def test_parallel(self):
        result = run(dict(self.case,arrangement="parallel",axial_conduction=False,axial_reference_tolerance=None),"exchanger")
        # Parallel outlet difference contracts by 1/(1+UA_cell*(1/C1+1/C2)).
        n = self.case["cells"]
        expected = 30/(1+result["ntu"]*1.5/n)**n
        self.assertAlmostEqual(result["hot_outlet_K"]-result["cold_outlet_K"],expected)

    def test_axial(self):
        result = run(self.case,"exchanger")
        self.assertEqual(solve(result["model"]),result["solution"])
        self.assertLess(result["axial_change_W"],0)
        self.assertAlmostEqual(result["exchanged_W"],result["continuous_no_axial_W"]+
                               result["mixing_error_W"]+result["axial_change_W"])
        self.assertAlmostEqual(result["imbalance_W"],0)
        self.assertTrue(all(290<t<320 for t in result["wall_midplane_K"]))

    def test_limits(self):
        for patch in (dict(cells=0), dict(cold_inlet_K=330), dict(arrangement="cross"),
                      dict(width_m=-1), dict(hot_h_W_m2K=0), dict(axial_conduction=1)):
            with self.assertRaises(ValueError):
                run(dict(self.case,**patch),"exchanger")

    def test_axial_control(self):
        # Equal films and capacity rates in parallel flow give a spatially
        # constant wall temperature, even with finite axial conductivity.
        result = run(dict(self.case,arrangement="parallel",cold_capacity_W_K=1),"exchanger")
        ref = result["axial_reference"]
        self.assertEqual(ref["status"],"converged")
        self.assertAlmostEqual(ref["axial_change_W"],0,places=7)
        for value in ref["wall_midplane_K"]:
            self.assertAlmostEqual(value,305)

    def test_grid_independence(self):
        a,b = [run(dict(self.case,cells=n),"exchanger")["axial_reference"] for n in (4,64)]
        self.assertEqual(a["exchanged_W"],b["exchanged_W"])
        self.assertLess(abs(a["imbalance_W"]),1e-10)
        self.assertLess(abs(b["discrete_error_W"]),abs(a["discrete_error_W"]))
        self.assertLess(b["max_abs_wall_error_K"],a["max_abs_wall_error_K"])

    def test_unresolved(self):
        ref = run(dict(self.case,reference_max_nodes=9),"exchanger")["axial_reference"]
        self.assertEqual(ref["status"],"unresolved")
        self.assertNotIn("discrete_error_W",ref)
