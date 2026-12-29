import unittest
from itertools import product

import numpy as np

from benchmarks.base_band import experiment
from os_physics.solid_gauges import _segmented_range, base_gauges


def record(values, triggers):
    return dict(times_s=[0.,1.,2.], strain=values, window_s=[0.,2.],
                samples=dict(times_s=triggers))


class SegmentClock(unittest.TestCase):
    def test_linear(self):
        # Common offset cancels. The two times are 0.5 s on either
        # side of the anchor, with distinct rate allowances.
        a = record([0.,1.,2.], [.5])
        b = record([0.,1.,2.], [1.5])
        settings = dict(anchor_s=1., cuts_s=[1.], rates_ppm=[[-1e5,2e5],[-3e5,1e5]])
        row = _segmented_range(a, b, **settings)
        np.testing.assert_allclose(row["enclosure"], [.8,1.15])
        row = _segmented_range(a, b, **settings, offset_s=[-.2,.2])
        self.assertAlmostEqual(row["witnesses"]["min"]["indicated_strain"], .8)
        self.assertAlmostEqual(row["witnesses"]["max"]["indicated_strain"], 1.15)
        with self.assertRaisesRegex(ValueError, "shutter"):
            _segmented_range(a, b, **settings, offset_s=[-.45,.2])

    def test_internal_corner(self):
        a = record([0.,0.,0.], [.9])
        b = record([0.,1.,0.], [.9])
        row = _segmented_range(a, b, anchor_s=0., cuts_s=[], rates_ppm=[[-2e5,3e5]])
        self.assertGreaterEqual(row["enclosure"][1], 1.)
        self.assertLess(row["witnesses"]["max"]["indicated_strain"], 1.)
        for cuts in ([1.,1.], [np.nan], [2.,1.]):
            with self.assertRaises(ValueError):
                _segmented_range(a, b, anchor_s=0., cuts_s=cuts, rates_ppm=[[0,0]]*(1+len(cuts)))

    def test_filter(self):
        a = record([0.,0.,0.], [.5])
        b = dict(record([0.,1.,2.], [.5,1.5]), readout=dict(tau_s=1., initial_strain=1.))
        row = _segmented_range(a, b, anchor_s=.75, cuts_s=[1.],
                               rates_ppm=[[-2e5,2e5]]*2, offset_s=[-.2,.2])
        for u,v,d in product([-.2,.07,.2], repeat=3):
            times = np.array([.5-.25*u,1.5+.25*u+.5*v])+d
            exact = (times-1+2*np.exp(-times)).mean()
            self.assertLessEqual(row["enclosure"][0], exact)
            self.assertGreaterEqual(row["enclosure"][1], exact)

    def test_gauge_pair(self):
        case = experiment(128, .006, .012, 3)
        case["pairs"]["diagonal"]["shared_segments"] = dict(
            anchor_s=.03, cuts_s=[.02,.03,.05], rates_ppm=[[-2000,2000]]*4,
            offset_s=[-.001,.001], panels=64)
        row = base_gauges(**case)["pairs"]["diagonal"]["sampled"]["shared_segment_range"]
        self.assertLess(row["witnesses"]["min"]["indicated_strain"], 12e-6)
        self.assertGreater(row["witnesses"]["max"]["indicated_strain"], 12e-6)
        self.assertLess(row["bound"], 3e-9)
