import unittest

import numpy as np

from benchmarks.base_gate_axes import real, replay, schedules
from benchmarks.base_shutter import partition


class FixedSchedules(unittest.TestCase):
    def test_select_channels(self):
        history = np.array([0., .03]), lambda t: -t**2/2
        partitioned = partition([history]*2, np.array([.003, .009]), 1e-20, 4, 2000.)
        gates = schedules({"rate_partition": partitioned})
        for key in ("minimum", "maximum"):
            a, b = np.mean(gates["independent_"+key], axis=1)
            self.assertAlmostEqual(b-a, partitioned[key]["independent_witness_rad"])
        with self.assertRaises(ValueError):
            replay(1, 1, 1, {"invalid": [[.001, .002], [.004, .003]]})

    @unittest.skipUnless(np.finfo(real).nmant > 52, "requires extended precision")
    def test_modal_values(self):
        # 2x1x1 all-mode exponential at a62a8e0 witness endpoints.
        gates = {"independent_maximum": [[.00399, .006986], [.011016, .020022]],
                 "shared_minimum": [[.00601, .009008], [.011004, .019989]]}
        row = replay(1, 1, 1, gates)
        self.assertAlmostEqual(row["sensors"]["second"]["coverage"], .5)
        self.assertAlmostEqual(row["readings_rad"]["independent_maximum"],
                               5.119219915186956e-5, delta=1e-14)
        self.assertAlmostEqual(row["readings_rad"]["shared_minimum"],
                               4.1360183173646956e-5, delta=1e-14)
