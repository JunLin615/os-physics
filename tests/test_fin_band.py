from fractions import Fraction
import unittest

import numpy as np

from benchmarks.fin_band import C, L, M, RHO, blind_phase, response, study


class HarmonicClock(unittest.TestCase):
    def test_phase_against_scan(self):
        t = np.array([0., .2, .4, .61, .81, 1.02])
        for f in (.12, 2.5, 3.51, 50.):
            row = blind_phase(t, f)
            angle = 2*np.pi*f*t
            actual = max(abs(np.sin(angle+np.pi*float(Fraction(row["phase_pi"])))))
            self.assertAlmostEqual(actual, row["sampled_peak"])
            scan = abs(np.sin(angle+np.linspace(0, np.pi, 10001)[:, None])).max(axis=1)
            self.assertLessEqual(actual, min(scan)+1e-12)
            self.assertLess(min(scan)-actual, .0002)
        self.assertEqual(blind_phase(t, 50.)["sampled_peak"], 0.)
        with self.assertRaises(ValueError):
            blind_phase([.011], 1.)

    def test_finite_harmonic(self):
        for f in (.0001, .1, 1.):
            s = 2j*np.pi*f
            q = np.sqrt(M**2+s*RHO*C/15)
            ratio = np.cosh(q*(L-.015))/np.cosh(q*(L-.008))
            self.assertAlmostEqual(response(f, .007, .2, .1), ratio*(1+s*.2)/(1+s*.1))
        self.assertTrue(np.isfinite(response(50., .007, 0., 0.)))

    def test_speed_limit(self):
        row, = study([(np.array([0., .2, .4]), None, None)], [2.5], near_s=.2)
        self.assertEqual(row["clocks"][0]["near_sample_K"], 0.)
        self.assertAlmostEqual(row["near_peak_K"]*5*np.pi, 1.)
        self.assertGreater(row["boundary_peak_K"], .2)
        self.assertLess(row["far_peak_K"], 1e-4)
