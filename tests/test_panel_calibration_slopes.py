from math import ceil, sqrt
import unittest

from numpy.polynomial.legendre import leggauss

from benchmarks.panel_joint_readout import calibration_slopes
from benchmarks.panel_scenarios import experiment
from benchmarks.panel_volume import experiment as volume


class CalibrationSlopes(unittest.TestCase):
    def test_piecewise_quadrature(self):
        x, weights = leggauss(3)
        for contrast in (0., .49, -.51, 1., -1.):
            limits = calibration_slopes(contrast)
            for channel, bound in limits.items():
                load = drive = exchange = 0.
                for lo, hi in [(0., .55), (.55, .95), (.95, 1.)]:
                    for z in range(4):
                        patch = lo == .55 and z < 2
                        g = (1+(-1)**z*contrast) if patch else 0.
                        trace = .05+(g if patch else .1)
                        for y, w in zip(lo+(1+x)*(hi-lo)/2, weights*(hi-lo)/8):
                            flux = 2*y-1
                            exchange += w*g*g/trace
                            if patch and channel == "bead":
                                drive += w*flux
                            if not patch or channel == "solid":
                                load += w*flux*flux/trace
                self.assertEqual(bound, ceil((drive+sqrt(load*exchange))/.00205))
        with self.assertRaises(ValueError):
            calibration_slopes(-1.1)

    def test_cold_and_cooling_secants(self):
        for channel, limit in calibration_slopes(.51).items():
            bead, rejected = float(channel == "bead"), float(channel == "rejected")
            for result in (experiment(8, 4, 1.e4, bead, rejected, .51, wire_J_K=.002),
                           volume(3, 6, 4, bead=bead, rejected=rejected, depth_contrast=.51,
                                  wire_J_K=.002, cells=8)):
                for key, end, width in [("short", "cooling", .02), ("switch", "final", .1)]:
                    self.assertLess(abs(result[key]), limit*width)
                    self.assertLess(abs(result[end]-result[key]), limit*width)
