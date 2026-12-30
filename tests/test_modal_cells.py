from fractions import Fraction as Q
import math
import unittest
from unittest.mock import patch

import numpy as np

from os_physics.modal_pencil import _estimate
from os_physics.modal_reduction import clock_drive_envelope, scan_clock_cells, scan_histories


class ClockCells(unittest.TestCase):
    def setUp(self):
        loads = [[[0, 1]]*2]
        p = [0, 1]
        self.args = (np.eye(2), np.diag([.25, 1]), [.25, 1], np.eye(2), [1],
                     [0, 6], loads, p, loads, p, [0, 0], [[1.5, 2.5]])
        self.opts = dict(mass_per_s=0, stiffness_s=0, offset_s=(0, 2), rate=(1, 1))

    def test_interior_peak(self):
        # Unit step -> 1-cos(t), gate centered at 2+offset.
        exact = 1+2*math.sin(.5)
        widths = []
        for n in (1, 8):
            results = []
            for cell in scan_clock_cells(*self.args, **self.opts, divisions=(n, 1)):
                rows = [report[1]["affine_m"][0] for report in cell["reports"]]
                results.append(clock_drive_envelope(rows)["peak_m2"])
            lo, hi = (math.sqrt(max(col)) for col in zip(*results, strict=True))
            self.assertLess(lo, exact)
            self.assertGreater(hi, exact)
            widths.append(hi-lo)
        self.assertLess(widths[1], widths[0]/16)

    def test_reuse_and_coverage(self):
        args = list(self.args)
        args[6] = [*args[6], [[0, 2]]*2]
        args[8] *= 2
        opts = dict(self.opts, rate=(.75, 1.25), contrasts=[[-2]])
        with patch("os_physics.modal_reduction._estimate", wraps=_estimate) as audit:
            rows = list(scan_clock_cells(*args, **opts, divisions=(3, 2)))
            self.assertEqual(audit.call_count, 2)
        self.assertEqual(len(rows), 6)
        for idx, cell in enumerate(rows):
            i, j = divmod(idx, 2)
            self.assertEqual(cell["offset_s"], (Q(i*2, 3), Q(i*2+2, 3)))
            self.assertEqual(cell["rate"], (.75+j/4, 1+j/4))
            local = dict(opts, offset_s=cell["offset_s"], rate=cell["rate"], affine=True)
            self.assertEqual(cell["reports"], scan_histories(*args, **local))
            self.assertGreater(cell["reports"][1][1]["readout_error_m"][0], 0)

    def test_bad_grid(self):
        for grid in ((0, 1), (2, -1), (True, 2), (3, 1.5), (1,)):
            with self.assertRaises(ValueError):
                list(scan_clock_cells(*self.args, **self.opts, divisions=grid))
