import unittest

import numpy as np
from scipy.linalg import expm

from benchmarks.base_probe_wave_drag import (
    ACCEL, CONTROL, DRAG, EDGES, INITIAL, SIZE, SPEED, TAU, TIMES, green, modes, request)
from os_physics.project import run


class Drag(unittest.TestCase):
    def test_undamped_echo_and_drag_before_normal_arrival(self):
        for drag in (0., DRAG):
            reference = green(32, drag)
            for axis, c in enumerate(SPEED):
                delay = SIZE[0]/c
                tau = TAU[axis]
                # State [area, indicator, relative position, velocity, forcing, slope].
                g = np.diag(np.ones(5), 1)
                g[1, 1:3] = [-1/tau, 1/tau]
                g[3, 3] = -drag
                end = EDGES[-1] if not drag else min(delay, EDGES[-1])
                cuts = sorted(t for t in set(EDGES) | set(TIMES) | set(TIMES+delay) if t <= end)
                state = np.zeros(6)
                state[1] = INITIAL[axis]
                saved = [0.]
                for lo, hi in zip(cuts, cuts[1:]):
                    t = np.array([lo, hi])
                    a, b = (-np.interp(t, TIMES, ACCEL[axis])
                            +2*np.interp(t-delay, TIMES, ACCEL[axis], left=0.))
                    state[4:] = a, (b-a)/(hi-lo)
                    state = expm((hi-lo)*g) @ state
                    if hi in EDGES:
                        saved.append(state[0])
                expected = np.diff(saved)/np.diff(EDGES[:len(saved)])
                np.testing.assert_allclose(reference[:len(expected), axis], expected,
                                           rtol=0., atol=1e-17)

    def test_series_and_green_controls(self):
        reference = green(48)
        full, tail = modes()
        coarse, old = modes(4096)
        self.assertLess(np.max(abs(reference-green(32))), CONTROL)
        self.assertLess(np.max(abs(reference-full)), CONTROL)
        self.assertGreater(old.max(), CONTROL)
        self.assertLess(tail.max(), CONTROL)
        self.assertTrue(np.all(abs(coarse-full) <= old+tail+1e-18))
        with self.assertRaises(ValueError):
            modes(0)
        with self.assertRaises(ValueError):
            modes(8, 900.)

    def test_original_primary_failures(self):
        result = run(request(), "base_history")
        self.assertEqual(result["count"], 324)
        values = np.array([result["relative_probes"][a]["candidates"][0]["predicted_m"]
                           for a in "xyz"]).T
        error = np.linalg.norm(values-green(48), axis=1)
        np.testing.assert_array_equal(error > 1e-8, [False, False, True, True, True, True])
