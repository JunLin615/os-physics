import unittest

import numpy as np

from benchmarks.base_probe_arrival_plane import readout
from benchmarks.base_probe_wave_drag import SIZE, modes
from benchmarks.base_probe_wave_location import box, study
from benchmarks.base_probe_wave_quadrature import tip_field


class Location(unittest.TestCase):
    def test_interior_peak_and_gate_tradeoff(self):
        lo, hi = np.zeros(2), np.array(SIZE[1:])
        field = np.zeros((2, 3, 3, 3))
        field[0, 0, 1] = 1.
        field[1, 0] = 1.-field[0, 0]
        (floor, upper, *_), sampled = box(field, 2, lo, hi)
        self.assertLessEqual(floor, .5)
        self.assertGreaterEqual(upper, 1.)
        self.assertAlmostEqual(sampled.min(), 1., places=14)
        self.assertLessEqual(study(limit=1)["splits"], 1)
        self.assertFalse(study(limit=1)["resolved"])

    def test_direct_witnesses_and_causal_guard(self):
        for p in (1, 2):
            out = study(p)
            self.assertTrue(out["resolved"])
            self.assertGreater(out["minimum_peak_m"][0], 1e-8)
            field = tip_field(p, 1, 1)
            reference, _ = modes()
            for name in ("minimum", "maximum"):
                y, z = [readout(2//p, p, .1*q/l) for q, l in
                        zip(out[name+"_witness_yz_m"], SIZE[1:], strict=True)]
                reading = np.einsum("gijk,j,k->gi", field, y, z)
                peak = np.linalg.norm(reading-reference, axis=1).max()
                a, b = out[name+"_peak_m"]
                self.assertLessEqual(a, peak)
                self.assertLessEqual(peak, b)
                self.assertLessEqual(b-a, out["tolerance_nm"]*1e-9)
        self.assertLess(study(2, 0, 0)["maximum_peak_m"][1], 1e-8)
        for spec in (dict(z_mm=5), dict(y_mm=0), dict(limit=0), dict(tolerance_nm=-1)):
            with self.assertRaises(ValueError):
                study(**spec)
