import unittest

import mpmath as mp

from benchmarks.replay_axial import audit, axial, sampled


class Axial(unittest.TestCase):
    def test_unforced_and_step(self):
        with mp.workdps(50):
            times = [mp.mpf(0), mp.mpf(".01"), mp.mpf(".03")]
            path = axial(times, [1]*3, mp.mpf(0))
            w = mp.sqrt(12000)
            for (x, v), t in zip(path, times):
                self.assertLess(abs(x-(mp.cos(w*t)-1)/4800), mp.mpf("1e-48"))
                self.assertLess(abs(v+w*mp.sin(w*t)/4800), mp.mpf("1e-48"))
            self.assertEqual(axial(times, [0]*3, mp.mpf(1))[-1], (0, 0))
            self.assertEqual(sampled(times, [1]*3, times[1], mp.mpf(".01")), 1)

    def test_different_decisions(self):
        coarse, fine = audit(32), audit(64)
        self.assertGreater(abs(coarse["indicated"]), 3.9e-6)
        self.assertLess(abs(float(coarse["continuous"])), 3.9e-6)
        self.assertEqual(fine["continuous"], coarse["continuous"])
        self.assertLess(abs(fine["indicated"]), 3.9e-6)
        for report in (coarse, fine):
            self.assertLess(max(map(abs, report["strain_errors_J"])), 1e-16)
            self.assertLess(max(map(abs, report["kinetic_errors_J"])), 1e-16)
            self.assertLess(abs(report["arithmetic_error"]), 1e-16)
