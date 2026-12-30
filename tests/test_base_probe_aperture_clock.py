"""Check the common clock using tiny gates and independent lag residues."""
from fractions import Fraction as Q
import unittest

import numpy as np

from benchmarks.base_probe_aperture_clock import compare, envelope
from benchmarks.base_probe_ritz_time import reference


class ApertureClock(unittest.TestCase):
    def test_cancellation(self):
        line = np.array([10., 1., 2., .1])
        out = compare(np.stack([line, line]))
        self.assertEqual(out["shared_pm"], [-.2, .2])
        np.testing.assert_allclose(out["independent_pm"], [-6.2, 6.2])

    def test_residues(self):
        square = np.array([1e6, 4e6])
        decay = np.array([120., 420.])
        times = [0., .004, .02, .04]
        force = np.array([[0., 1.], [1., 1.], [-.2, .7], [.1, -.4]])
        row = np.array([.01, -.03])
        labels = [[t, float(np.nextafter(t, 1.))] for t in (.004, .02)]
        tau = .0035
        lines = envelope(square, row, force, decay, times, tau, labels)
        split = envelope(square, row, force, decay, times, tau, labels, divisions=2)
        self.assertTrue(np.all(split[:, 3] < np.tile(lines[:, 3], 2)))
        with self.assertRaises(ValueError):
            envelope(square, row, force, decay, times, tau, labels, divisions=False)
        for x, y in ((-1, -1), (-1, 1), (0, 0), (1, -1), (1, 1)):
            samples = [str(Q(t)*(1+Q(y, 10000))+Q(1+x, 100000)) for pair in labels for t in pair]
            check = reference(square, row, force, times, tau, samples, 60, decay=decay)
            residual = np.array(check, float)*1e12-lines[:, :3] @ [1, x, y]
            self.assertTrue(np.all(abs(residual) < lines[:, 3]))
            half = split[:2] if x < 0 else split[2:]
            residual = np.array(check, float)*1e12-half[:, :3] @ [1, 2*x+(1 if x < 0 else -1), y]
            self.assertTrue(np.all(abs(residual) < half[:, 3]))
