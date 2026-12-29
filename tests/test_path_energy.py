import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve


class PathEnergy(unittest.TestCase):
    def test_signed_integrals(self):
        for method in ("exponential", "sparse_exponential", "backward_euler"):
            result = solve(dict(kind="thermal", power_W=[0,0], capacity_J_K=[.01,0],
                                fixed_K={"1": 300}, initial_K=[310,300], times_s=[0,2],
                                links=[[1,0,.02]], integrator=method, path_energy=True))
            paths = result["intervals"][0]["paths"]
            expected = .1*(1-(.2 if method=="backward_euler" else np.exp(-4)))
            self.assertEqual(paths["nodes"], [[1,0]])
            self.assertAlmostEqual(paths["link_J"][0], -expected)
            self.assertAlmostEqual(paths["sink_J"][1], expected)
            np.testing.assert_allclose(paths["imbalance_J"], 0, atol=1e-13)

    def test_no_paths(self):
        case = dict(kind="thermal", power_W=[1], capacity_J_K=[1], initial_K=[300],
                    times_s=[0,1], path_energy=True)
        paths = solve(case)["intervals"][0]["paths"]
        self.assertEqual(paths["nodes"], [])
        self.assertEqual(paths["exported_J"], [0])
        with self.assertRaisesRegex(ValueError, "path_energy"):
            solve(dict(case, times_s=None))

    def test_moving(self):
        case = json.loads((Path(__file__).parents[1]/"examples/sliding_passive.json").read_text())
        case["network"]["path_energy"] = True
        # Parallel path through a permanent link.
        case["network"]["links"] = [[0,4,.001]]
        result = solve(case)["thermal_feedback"]["replay"]
        for row, interval in zip(result["history"], result["thermal"]["intervals"]):
            side = row["side_energy"]
            paths = interval["paths"]
            self.assertEqual(paths["nodes"][1:], [link[:2] for link in row["contact_links"]])
            self.assertAlmostEqual(side["a"]["exported_J"], sum(row["contact_J"])+paths["link_J"][0])
            self.assertAlmostEqual(side["a"]["exported_J"], -side["b"]["exported_J"])
            for item in side.values():
                self.assertLess(abs(item["imbalance_J"]), 1e-12)

    def test_cavity_and_conduction(self):
        case = dict(kind="thermal", power_W=[0,0], capacity_J_K=[0,0],
                    fixed_K={"0":310,"1":300}, initial_K=[310,300], times_s=[0,2],
                    links=[[1,0,.02]], path_energy=True,
                    enclosures=[dict(nodes=[0,1], emissivity=[1,1], area_m2=[.01,.01],
                                     view_factors=[[0,1],[1,0]], source="synthetic black pair")])
        paths = solve(case)["intervals"][0]["paths"]
        expected = .02*5.670374419e-8*(310**4-300**4)
        self.assertEqual(paths["nodes"], [[1,0],[0,1]])
        self.assertAlmostEqual(paths["link_J"][0], -.4)
        self.assertAlmostEqual(paths["enclosure_J"][0], expected)
        self.assertAlmostEqual(paths["sink_J"][1], .4+expected)
