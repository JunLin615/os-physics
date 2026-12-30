import unittest

from benchmarks.base_probe_basis_replay import compare
from benchmarks.base_probe_spectrum_swap import study


class SwappedSpectrum(unittest.TestCase):
    def test_inactive_and_active_changes(self):
        _, data = compare(low=2, high=3, count=9)
        changed = {k: v.copy() for k, v in data.items()}
        changed["square_2"][-1] *= 1.001
        changed["square_3"][0] *= .999
        rows = study(data, changed, low=2, high=3, count=9)["scenarios"]
        baseline, inactive, active, both = [row["report"] for row in rows]
        self.assertEqual(inactive, baseline)
        self.assertNotEqual(active["input_sha256"], baseline["input_sha256"])
        self.assertNotEqual(active["rows"][1]["norm_m"], baseline["rows"][1]["norm_m"])
        self.assertEqual(active, both)
        changed["square_2"][0] = -1.
        with self.assertRaises(ValueError):
            study(data, changed, low=2, high=3, count=9)
