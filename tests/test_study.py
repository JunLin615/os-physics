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

    def test_replay_nested_reading(self):
        from os_physics.project import record,replay
        case = json.loads((ROOT/"studies/stop_variants.json").read_text())
        key = "rows/1/delta/load_N"
        saved = record(case,source="synthetic",revision="test",analysis="variants",
                       readings={key:dict(unit="N",absolute=1e-6)})
        self.assertTrue(replay(saved)["within"])
        self.assertAlmostEqual(saved["fields"]["rows"][1]["delta"]["load_N"],462.264150943)
        saved["case"]["variants"]["open"]["anchors/right/stop/gap_m"] = 1e-6
        self.assertFalse(replay(saved)["within"])

    def test_analysis_variants(self):
        from os_physics.project import run
        from benchmarks.feed_logs import study
        base = study()
        inputs = dict(analysis="calorimetry",base=base,
                      variants={"biased":{"feeds":study(True)["feeds"]}},
                      metrics={"error_J":"sum_absolute_feed_residuals_J/0"})
        row = run(inputs,"variants")["rows"][1]
        self.assertAlmostEqual(row["delta"]["error_J"],2.)
        with self.assertRaisesRegex(ValueError,"nested"):
            run(dict(inputs,analysis="variants"),"variants")
