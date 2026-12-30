from fractions import Fraction as Q
from math import factorial
import unittest

import numpy as np

from benchmarks.base_probe_ritz_time import reference
from os_physics.modal_gate_box import averages, clock_averages


class GateBox(unittest.TestCase):
    def test_triple_pole(self):
        # y=1-(1+t+t²/2) exp(-t), integral to 1 is -2+11/(2e).
        low, high = averages(np.array([1]), [np.float32(2)], [1], np.arange(2),
                             [[1], [1]], [[0, 1]], 1)[0]
        for n in (48, 49):
            target = -2+Q(11, 2)*sum(Q((-1)**k, factorial(k)) for k in range(n))
            self.assertLess(low, target)
            self.assertGreater(high, target)
        self.assertLess(high-low, Q(1, 10**42))

    def test_signed_crossing_and_adjacent_times(self):
        times = [0., .05, .2, 6.]
        windows = [[.05, .5], [5., np.nextafter(5., 6.)], [.03, .1]]
        force = np.array([[.2, .1], [-.9, 0.], [.1, -.5], [.3, .6]])
        k, d, p = [4., 4.], [0., 5.], [-1., .4]
        y = reference(k, p, force, times, .5, np.ravel(windows), 90, decay=d)
        for (a, b), x in zip(averages(k, d, p, times, force, windows, .5), y, strict=True):
            self.assertLess(a, Q(str(x)))
            self.assertGreater(b, Q(str(x)))
            self.assertLess(b-a, Q(1, 10**24))

    def test_unfiltered_cancellation(self):
        bounds = averages([100., 100.], [0., 0.], [1., -1.], [0, 1],
                          [[1., 1.], [2., 2.]], [[0, 1]])
        self.assertLessEqual(bounds[0][0], 0)
        self.assertGreaterEqual(bounds[0][1], 0)
        with self.assertRaises(ValueError):
            averages([1], [1], [1], [0, 1], [[0], [1]], [[0, 2]])

    def test_rate_and_delay_against_residues(self):
        # Include negative labels, a crossing of a slope jump and a
        # one-ulp gate. Build transformed times before any float rounding.
        times = [-1., 0., 2.]
        windows = [[-.5, .5], [1., np.nextafter(1., 2.)]]
        k, d, p = [16., 4.], [0., 5.], [-1., .4]
        force = np.array([[.1, -.3], [.9, .4], [-.3, 1.]])
        u = Q(1, 1024)
        box = clock_averages(k, d, p, times, force, windows, .5,
                             rate=(1-u, 1+u), offset_s=(-2*u, u))
        from mpmath import mp
        with mp.workdps(90):
            for offset in (-2*u, 0, u):
                for rate in (1-u, 1, 1+u):
                    edges = [mp.mpf(str(rate*Q(t)+offset)) for t in np.ravel(windows)]
                    y = reference(k, p, force, times, .5, edges, 90, decay=d)
                    for (a, b), x in zip(box, y, strict=True):
                        self.assertLess(a, Q(str(x)))
                        self.assertGreater(b, Q(str(x)))
                        self.assertLess(b-a, Q(1, 500))

    def test_fixed_clock_and_domain(self):
        args = ([1], [1], [1], [-1, 2], [[0], [1]], [[-1, 1]])
        self.assertEqual(averages(*args), clock_averages(*args, offset_s=(0, 0), rate=(1, 1)))
        for offset, rate in [((0, 1), (1, 2)), ((1, 0), (1, 1)), ((0, 0), (0, 1))]:
            with self.assertRaises(ValueError):
                clock_averages(*args, offset_s=offset, rate=rate)

    def test_clock_contrasts(self):
        # Two adjacent half-gates recover the full gate identically.
        windows = [[0., .5], [.5, 1.], [0., 1.]]
        args = ([4.], [0.], [1.], [0., 2.], np.ones((2, 1)), windows)
        opts = dict(offset_s=(0, .125), rate=(.875, 1.125))
        box = clock_averages(*args, **opts, contrasts=[[1, 1, -2], [-1, 1, 0]])
        self.assertEqual(box[0], (0, 0))
        # q=(1-cos(2t))/4, exact mean from the primitive.
        def mean(a, b):
            return .25-(np.sin(2*b)-np.sin(2*a))/(8*(b-a))
        for offset in (0, .04, .125):
            for rate in (.875, 1., 1.125):
                a, b, c = offset, offset+.5*rate, offset+rate
                delta = mean(b, c)-mean(a, b)
                self.assertLess(box[1][0], delta)
                self.assertGreater(box[1][1], delta)
        with self.assertRaises(ValueError):
            clock_averages(*args, **opts, contrasts=[[1, 2]])

    def test_many_projections(self):
        k, d = [1, 2], [1, 0]
        p = [[1, 0], [0, 0], [-1, .25]]
        args = ([0, 1], [[1, 2], [2, -1]], [[0, .3], [.2, .6]], .4)
        clock = dict(offset_s=(0, .125), rate=(.8, 1.25), contrasts=[[1, -1]])
        self.assertEqual(clock_averages(k, d, p, *args, **clock),
                         [clock_averages(k, d, row, *args, **clock) for row in p])
        with self.assertRaises(ValueError):
            averages(k, d, [[1]], *args)

    def test_indication_at_drive_origin(self):
        # First gate starts at a nonzero drive origin. Use exact alternating
        # bounds for the initial indication's integrated exponential.
        args = ([4], [0], [[1], [-3]], [2, 4], [[0], [0]], [[2, 3]], 1)
        first, second = averages(*args, initial=[2, -1])
        for n in (48, 49):
            target = 1-sum(Q((-1)**k, factorial(k)) for k in range(n))
            for (lo, hi), value in [(first[0], 2*target), (second[0], -target)]:
                self.assertLess(lo, value)
                self.assertGreater(hi, value)
        with self.assertRaises(ValueError):
            averages(*args[:-1], initial=1)
        with self.assertRaises(ValueError):
            averages(*args, initial=[1])

    def test_indication_on_continuous_clocks(self):
        args = ([1], [2], [1], [0, 2], [[1], [1]], [[0, 1]], 1)
        box, = clock_averages(*args, initial=.5, offset_s=(0, .01), rate=(.995, 1.005),
                              contrasts=[[1]])
        # The unit step with a triple pole, plus 0.5 exp(-t).
        def area(t):
            return t+(2.5+2*t+.5*t*t)*np.exp(-t)
        for offset in (0, .01):
            for rate in (.995, 1.005):
                value = (area(rate+offset)-area(offset))/rate
                self.assertLess(box[0], value)
                self.assertGreater(box[1], value)
