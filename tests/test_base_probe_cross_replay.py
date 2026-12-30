import io
import unittest

import numpy as np

from benchmarks.base_probe_cross_margin import study as margin
from benchmarks.base_probe_cross_replay import prepare, study


class FrozenReplay(unittest.TestCase):
    def test_repeat_without_modes(self):
        data = prepare(2, 3, 9)
        buffer = io.BytesIO()
        np.savez(buffer, **data)
        buffer.seek(0)
        with np.load(buffer, allow_pickle=False) as saved:
            replay = study(saved, [0., 398.3])
        self.assertEqual(replay, study(data, [0., 398.3]))
        direct = margin([398.3], low=2, high=3, count=9)
        self.assertAlmostEqual(replay["rows"][0]["norm_m"], direct["nominal_norm_m"], places=16)
        self.assertAlmostEqual(replay["rows"][1]["norm_m"],
                               direct["rows"][0]["both_early_norm_m"], places=16)
        with self.assertRaises(ValueError):
            study(data, [-1e8])
        with self.assertRaises(ValueError):
            study(dict(data, retained_force=data["retained_force"][:-1]), [0.])
