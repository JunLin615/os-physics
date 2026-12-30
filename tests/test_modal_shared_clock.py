from fractions import Fraction as Q
from itertools import product
import unittest

import numpy as np

from os_physics.modal_gate_box import clock_averages
from os_physics.modal_reduction import clock_drive_envelope, scan


class CommonClock(unittest.TestCase):
    def test_opposed_slopes(self):
        rows = [[[1, 1, 0, 0]], [[1, -1, 0, 0]]]
        for domain in ("box", "ball"):
            report = clock_drive_envelope(rows, domain=domain)
            self.assertEqual(report["peak_m2"], (4, 4))
            self.assertEqual(report["clock_corner"], (-1, -1))

    def test_corner_witness_and_interior(self):
        rows = [[[1, -1, 4, 1], [1, 2, 0, 0]],
                [[1, 1, 3, 1], [-1, 0, -4, 1]]]
        for domain in ("box", "ball"):
            report = clock_drive_envelope(rows, domain=domain)
            low, high = report["peak_m2"]
            ray = report["gain_ray"]
            norm2 = sum(x*x for x in ray) if domain == "ball" else 1
            for u, v in product((-1, Q(-1, 3), 0, 1), repeat=2):
                for i in range(2):
                    for signs in product((-1, 1), repeat=2):
                        y = [a+u*b+v*c+s*e for (a, b, c, e), s in
                             zip([row[i] for row in rows], signs, strict=True)]
                        value = sum(abs(x) for x in y)**2 if domain == "box" else sum(x*x for x in y)
                        self.assertLessEqual(value, high)
                        if i == report["objective"] and (u, v) == report["clock_corner"]:
                            dot = sum(x*g for x, g in zip(y, ray, strict=True))
                            self.assertGreaterEqual(dot**2, low*norm2)
        for bad in ([], [[(1, 2)]], [[[1, 0, 0, -1]]]):
            with self.assertRaises(ValueError):
                clock_drive_envelope(bad)

    def test_contrast(self):
        # Unit undamped step. Two adjacent half-gates recover a full gate.
        windows = [[0., .5], [.5, 1.], [0., 1.]]
        args = ([4.], [0.], [1.], [0., 2.], np.ones((2, 1)), windows)
        opts = dict(offset_s=(0, .125), rate=(.875, 1.125))
        zero, row = clock_averages(*args, **opts, contrasts=[[1, 1, -2], [-1, 1, 0]], affine=True)
        self.assertEqual(zero, (0, 0, 0, 0))

        def mean(a, b):
            return .25-(np.sin(2*b)-np.sin(2*a))/(8*(b-a))

        for u, v in product((-1, -.4, 0, .3, 1), repeat=2):
            t, r = (u+1)/16, 1+v/8
            a, b, c = t, t+.5*r, t+r
            measured = mean(b, c)-mean(a, b)
            self.assertLess(abs(measured-(row[0]+u*row[1]+v*row[2])), row[3])

    def test_mechanical_allowance(self):
        f = [[0, 1]]*2
        out = scan(np.eye(2), np.diag([1, 4]), [1, 4], np.eye(2), [1],
                   [0, 1], f, [0, 1], f, [0, 0], [0, 0], [[0, .1], [.2, .3]],
                   mass_per_s=0, stiffness_s=0, contrasts=[[-1, 2]], affine=True)[1]
        self.assertEqual(out["affine_m"], [[(0, 0, 0, Q(3, 2))]])

    def test_lagged_adjacent(self):
        from benchmarks.base_probe_ritz_time import reference
        from mpmath import mp

        times = [-1., 0., 2.]
        windows = [[-.5, .5], [1., np.nextafter(1., 2.)]]
        force = np.array([[.1, -.3], [.9, .4], [-.3, 1.]])
        opts = dict(offset_s=(-Q(1, 1024), Q(1, 1024)), rate=(Q(1023, 1024), Q(1025, 1024)))
        args = ([16., 4.], [0., 5.], [-1., .4])
        rows = clock_averages(*args, times, force, windows, .5, **opts,
                              contrasts=[[0, 1], [-1, 1]], affine=True)
        with mp.workdps(90):
            for u, v in product((-1, Q(1, 3), 1), repeat=2):
                edges = [mp.mpf(str(Q(t)*(1+Q(v, 1024))+Q(u, 1024))) for t in np.ravel(windows)]
                a, b = reference(args[0], args[2], force, times, .5, edges, 90, decay=args[1])
                for (mid, x, y, e), target in zip(rows, (b, b-a), strict=True):
                    self.assertLess(abs(mid+u*x+v*y-Q(str(target))), e)
                    self.assertLess(e, Q(1, 10000))

    def test_opposing_step_and_triangle(self):
        from os_physics.modal_reduction import drive_envelope

        def bound(affine):
            rows = []
            for values in ((1, 1, 1), (1.5, 0, 0)):
                force = [[0, t] for t in values]
                p = [0, 1]
                result = scan(np.eye(2), np.diag([.25, 1]), [.25, 1], np.eye(2), [1],
                              [0, 1, 4], force, p, force, p, [0, 0], [[2.3, 2.5]],
                              mass_per_s=0, stiffness_s=0, offset_s=(-.1, .1),
                              rate=(.99, 1.01), affine=affine)[1]
                rows.append(result["affine_m" if affine else "intervals_m"][0])
            envelope = clock_drive_envelope if affine else drive_envelope
            return envelope(rows, domain="box")["peak_m2"]

        # Integrate each exact unit-oscillator response after t=1.
        u = np.linspace(-.1, .1, 101)[:, None]
        v = np.linspace(.99, 1.01, 101)
        a, b = 2.3*v+u, 2.5*v+u
        first = lambda t: t-np.sin(t)
        second = lambda t: 1.5*(-np.sin(t)-np.cos(t)+np.cos(t-1))
        peak = ((abs(first(b)-first(a))+abs(second(b)-second(a)))/(b-a)).max()
        lo, hi = bound(True)
        self.assertLess(lo, peak**2)
        self.assertGreater(hi, peak**2)
        self.assertLess(hi, 2.45**2)
        self.assertGreater(bound(False)[1], 2.53**2)
