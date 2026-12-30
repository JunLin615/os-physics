import unittest
from unittest.mock import patch

import numpy as np
from scipy.sparse import csr_matrix

from benchmarks.fixture_band_turn import turns


class PeakTurns(unittest.TestCase):
    def test_single_oscillator(self):
        field = dict(mass_free=csr_matrix([[1.]]), tangent_free=csr_matrix([[100.]]),
                     bulk_free=csr_matrix([[75.]]))
        rows = turns(field, [1.], [1., 2.], [.5, 1.], .5, .02)
        self.assertEqual(rows["candidate_scales"], [])
        self.assertEqual(rows["failed"], [])
        for r in rows["scans"]:
            c = .5+1.5*r["scale"]
            exact = -c*1.5/(4*np.pi*np.sqrt(100.-c*c/2))
            self.assertAlmostEqual(r["slope_Hz"], exact, places=6)

    @patch("benchmarks.fixture_band_turn.scan")
    def test_minimum_and_failed_interval(self, scan):
        def solve(field, drive, frequencies, alpha, beta):
            if beta == .65:
                return dict(extrema=[], unresolved="test singularity")
            peak = dict(stationary_shift_Hz_per_beta_scale=beta*(beta-.7),
                        squared_curvature_m2_N2_Hz2=-1.)
            return dict(extrema=[peak], largest_candidate=peak)
        scan.side_effect = solve
        def run(scales):
            return turns({}, [1.], [1., 2.], scales, .5, 1.)
        self.assertEqual(run([.5, 1.])["candidate_scales"], [.7])
        missing = run([.5, .65, 1.])
        self.assertEqual(missing["candidate_scales"], [])
        self.assertEqual(missing["failed"][0]["scale"], .65)
