import unittest

import numpy as np

from benchmarks.base_probe_band import study
from benchmarks.base_probe_gain import study as direct


class LagBand(unittest.TestCase):
    def test_corner_predictions(self):
        args = [.95, 1.05], [.5e-6, 3e-6]
        for a, b in ((.001, .00105), (.00595, .006), (.0089, .009)):
            result = study([a, b], 1, [.001, .002], *args, 5, 1e-14)
            row = result["rows"][0]
            for offset in (.001, .0015, .002):
                for p in direct([a, b], [offset], *args)["rows"]:
                    point = p["candidates"][0]
                    error = np.abs(np.subtract(point["nominal_m"], row["nominal_m"]))
                    self.assertTrue(np.all(error*1.05 <= row["lag_allowance_m"]))
                    for cell in row["cells"]:
                        lo, hi = cell["offsets_s"]
                        if lo <= offset <= hi:
                            fit = point.get("joint_gain")
                            if cell["status"] == "compatible":
                                self.assertLessEqual(fit[0], cell["common_gain"][0])
                                self.assertGreaterEqual(fit[1], cell["common_gain"][1])
                            if cell["status"] == "excluded":
                                self.assertIsNone(fit)
            if a == .00595:
                self.assertIn("compatible", {c["status"] for c in row["cells"]})
            if a == .001:
                self.assertEqual({c["status"] for c in row["cells"]}, {"excluded"})
