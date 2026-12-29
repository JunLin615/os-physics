import json
from pathlib import Path
import unittest

import numpy as np

from os_physics import solve


class Snapshots(unittest.TestCase):
    def setUp(self):
        self.c = json.loads((Path(__file__).resolve().parents[1]/"examples/mirror_cycle.json").read_text())
        self.t = self.c["thermal"]

    def test_replay(self):
        self.t.update(snapshot_indices=[2,0,3,1],pose_indices=[1,0])
        r = solve(self.c)
        f = r["fields"]
        self.assertEqual([s["index"] for s in f["snapshots"]],[2,0,3,1])
        self.assertEqual(f["snapshots"][-1]["pose"], f["pose_history"][0]["pose"])
        self.assertEqual(f["snapshots"][2]["structure"], f["structure"])
        self.assertEqual(f["snapshots"][2]["flux_W_m2"],f["flux_W_m2"])
        np.testing.assert_allclose(f["snapshots"][1]["flux_W_m2"],0,atol=1e-9)
        a = r["anchors"]["end"]
        self.assertEqual(a["mirror_history"][2]["path_gradient"],a["mirror"]["path_gradient"])
        for row, mirror in zip(f["snapshots"],a["mirror_history"]):
            i = row["index"]
            self.assertEqual(mirror["time_s"], self.t["times_s"][i])
            delta = np.array(f["history_K"][i])-self.t["reference_K"]
            direct = solve(dict(r["case"]["structure"],kind="solid",delta_K=delta.tolist()))
            for key in ("stress_Pa","reaction_N","displacement_m","mid_displacement_m"):
                np.testing.assert_allclose(row["structure"][key],direct[key])
        slopes = [v["path_gradient"][1] for v in a["mirror_history"]]
        self.assertGreater(slopes[0],0)
        self.assertLess(slopes[-1],0)
        self.assertEqual(slopes[1],0)

    def test_selection(self):
        for bad in ([0,0],[4],[-1],[True]):
            self.t["snapshot_indices"] = bad
            with self.assertRaisesRegex(ValueError,"snapshot_indices"):
                solve(self.c)
        del self.t["snapshot_indices"]
        self.assertNotIn("snapshots",solve(self.c)["fields"])
