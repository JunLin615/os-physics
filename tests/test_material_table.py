import json
from pathlib import Path
import unittest

from benchmarks.aluminum import link, table
from os_physics import solve


class Import(unittest.TestCase):
    def test_link(self):
        case = link()
        self.assertAlmostEqual(solve(table())["max_relative"]["capacity_J_m3K"], .01746228)
        q = sum(max(0, v) for v in solve(case)["sink_W"])
        self.assertAlmostEqual(q, 4.864532924)
        case["fixed_K"] = {key: 121 if t == 120 else t for key, t in case["fixed_K"].items()}
        with self.assertRaisesRegex(ValueError, "range_K"):
            solve(case)

    def test_storage(self):
        text = (Path(__file__).parents[1]/"examples/material_table.json").read_text()
        fit = solve(json.loads(text))
        self.assertAlmostEqual(fit["steady"]["conductivity_law"]["slope_W_mK2"][0], .2)
        case = link()
        count = len(case["structure"]["nodes_m"])
        case.update(**fit["steady"], **fit["storage"], times_s=[0, 1], initial_K=[273.15]*count,
                    reference_K=273.15, fixed_K={str(i): [273.15, 293.15] for i in range(count)})
        result = solve(case)["intervals"][0]
        self.assertAlmostEqual(result["stored_J"], .08*.01**2*20*450*2500)
        self.assertAlmostEqual(result["imbalance_J"], 0)

    def test_reject(self):
        for rows in ("100,1", "100,1\n100,2", "100,0\n110,1",
                     "100,1\n110,2\n120,100", "100,1\n110,nan"):
            with self.assertRaises(ValueError):
                solve(dict(kind="material_table", source="test", reference_K=100,
                           csv_text="T_K,conductivity_W_mK\n"+rows))
        for update in (dict(source=" "), dict(density_kg_m3=None), dict(reference_K=150)):
            with self.assertRaises(ValueError):
                solve(dict(table(), **update))
