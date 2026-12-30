import unittest

import numpy as np

from benchmarks.shoe_strip_cross import compare
from benchmarks.shoe_strip_transfer import rocking, replay


class CommonShoe(unittest.TestCase):
    def test_mixed_history(self):
        r, = compare(steps=(1,), bins=1, force_level=0)["runs"]
        self.assertTrue(r["converged"])
        self.assertTrue(r["trace"][-1]["pair_exceeded"])
        cases = r["pressure_motion"]
        for name, i in (("cold_cold", 0), ("live_live", -1)):
            for k in ("work_J", "shoe_out_J"):
                self.assertEqual(cases[name][k], r["trace"][i][k])
        self.assertEqual(r["effects"]["normal_impulse_N_s"]["motion"], 0.)
        for case in cases.values():
            self.assertGreater(case["face_mean_slip_chord_m"], 0.)
            self.assertLess(abs(case["heat_defect_J"]), 1e-14)
        for f in r["effects"].values():
            self.assertAlmostEqual(f["total"], f["pressure"]+f["motion"]+f["interaction"],
                                   delta=1e-18)

    def test_heat_split_and_fixed_measure(self):
        rows = rocking()
        cuts = np.array([r["signed_Pa"] for r in rows])
        for share in (0., .3, 1.):
            h = replay(rows, bins=2, slip=True, fronts=cuts, slope_W_KN=0., share=share)
            self.assertAlmostEqual(h["shoe_storage_J"], h["work_J"]*share, delta=1e-20)
            self.assertAlmostEqual(h["platen_storage_J"], h["work_J"]*(1-share), delta=1e-20)
        with self.assertRaises(ValueError):
            replay(rows, fronts=cuts[:, :-1])
        with self.assertRaises(ValueError):
            replay(rows, share=1.1)
