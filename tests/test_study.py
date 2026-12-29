import json
from pathlib import Path
from unittest import TestCase
from os_physics.study import compare

ROOT = Path(__file__).parents[1]


class Study(TestCase):
    def test_sensitivity(self):
        case = json.loads((ROOT/"examples/monitor_post.json").read_text())
        study = json.loads((ROOT/"studies/mount.json").read_text())
        rows = compare(case, **study)["rows"]
        for row, expected in zip(rows, [1/400,1/300,1/600,0]):
            self.assertAlmostEqual(row["values"]["steady_rad"], expected)
        self.assertAlmostEqual(case["network"]["links"][1][2], .2)
        self.assertAlmostEqual(rows[3]["delta"]["steady_rad"], -.0025)

    def test_invalid_edit(self):
        with self.assertRaisesRegex(ValueError, "variant typo"):
            compare(dict(kind="thermal", power_W=[1], fixed_K={"0":300}),
                    {"typo":{"power_w/0":2}}, ["temperature_K/0"])
