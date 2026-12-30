import unittest

import numpy as np
from scipy.sparse import diags

from benchmarks.fixture_band_envelope import envelope


class BandDrift(unittest.TestCase):
    field = dict(mass_free=diags([1., 1.]), tangent_free=diags([100., 400.]),
                 bulk_free=diags([0., 400.]))

    def test_global_peak_switches_between_modes(self):
        edges = [0., .001, .0015, .003]
        args = self.field, [1., 2.], np.linspace(1., 4., 13), .5, .00125
        plain = envelope(*args, tolerance=1.e-5, budget=30)
        result = envelope(*args, tolerance=1.e-5, budget=30, beta_edges=edges)
        windows = result.pop("drift")
        self.assertEqual(result, plain)
        f = np.linspace(1., 4., 60001)
        w = 2*np.pi*f
        for (a, b), window in zip(zip(edges, edges[1:]), windows, strict=True):
            self.assertEqual(window["beta_s"], [a, b])
            peaks = []
            for beta in np.linspace(a, b, 9):
                h = 1/(100-w*w+.5j*w)+4/(400-w*w+1j*w*(.5+400*beta))
                peak = f[np.argmax(abs(h))]
                peaks.append(peak)
                self.assertTrue(any(lo <= peak <= hi for lo, hi in window["possible_intervals_Hz"]))
            if a == .001:
                self.assertGreater(peaks[0], 3.)
                self.assertLess(peaks[-1], 2.)
                self.assertFalse(any(lo <= 2.5 <= hi for lo, hi in window["possible_intervals_Hz"]))

    def test_invalid_edges(self):
        for edges in ([.1], [.1, .1], [.1, -.2], [.1, np.nan]):
            with self.assertRaises(ValueError):
                envelope(self.field, [1., 2.], [1., 4.], .5, .001,
                         tolerance=.01, budget=1, beta_edges=edges)
