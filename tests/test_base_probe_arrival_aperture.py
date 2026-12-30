import unittest

from mpmath import mp
import numpy as np
from scipy.linalg import expm, solve

from benchmarks.base_probe_arrival import ACC, TAU, TICKS, request
from benchmarks.base_probe_arrival_aperture import GATES_US, clearance, envelope, study
from os_physics.solid_modes import _sparse_system


class Aperture(unittest.TestCase):
    def test_integrated_trace_against_quadrature(self):
        ctx = mp.clone()
        ctx.dps = 45
        r = ctx.mpf(".00001")
        onset = ctx.sqrt((ctx.mpf(".04")+(.027-r)**2+(.044-r)**2)/1920)
        scale = ctx.sqrt(ctx.mpf(".002")*(3250**2+2000**2)/20)/r
        first, bounds = envelope(float(r), np.array(GATES_US)*1e-6)
        self.assertAlmostEqual(first, float(onset))
        for pair, bound in zip(GATES_US, bounds, strict=True):
            a, b = [ctx.mpf(str(t))*ctx.mpf("1e-6")-onset for t in pair]
            value = ctx.quad(lambda s: s*ctx.sqrt(s)*((b-s)**2-max(a-s, 0)**2),
                             sorted({0, max(a, 0), b}))
            self.assertAlmostEqual(bound/float(scale*value/(2*(b-a)*TAU)), 1., places=9)
        self.assertEqual(envelope(.00001, [[0., .004]])[1][0], 0.)

    def test_clearance_and_invalid_inputs(self):
        triangle = [[.2, 0., 0.], [.2, 1., 0.], [.2, 0., 1.]]
        point = dict(vertices=[0, 1, 2], weights=[.2, .4, .4])
        self.assertAlmostEqual(clearance(triangle, point), .1)
        for r, gates in [(0., [[0., .004]]), (.001, [[0., .004]]),
                         (.0001, [[.004, .004]]), (.0001, [[0., .006]])]:
            with self.assertRaises(ValueError):
                envelope(r, gates)

    def test_short_gate_against_full_coordinate_exponential(self):
        data = request(2)["structure"]
        free, k, m, mass, _ = _sparse_system(**data)
        n = len(free)
        xyz = np.asarray(data["nodes_m"])
        lift = np.tile(np.eye(3)[:, :2], (len(xyz), 1))
        gen = np.zeros((2*n+6, 2*n+6))
        gen[:n, n:2*n] = np.eye(n)
        gen[n:2*n, :n] = solve(m.toarray(), -k.toarray())
        gen[n:2*n, -4:-2] = solve(m.toarray(), -(mass @ lift)[free])
        gen[-4:-2, -2:] = np.eye(2)
        # Three mm overlap across the face diagonal of a 50 mm cell.
        obs = np.zeros(3*len(xyz))
        for j, (x, y, z) in enumerate(xyz):
            if x > .19 and min(y, z) > .04:
                obs[3*j] = .06 if y == z else -.06
        gen[-6, :n] = obs[free]/TAU
        gen[-6, -6] = -1/TAU
        gen[-5, -6] = 1.
        state = np.zeros(len(gen))
        times = np.asarray(TICKS)*100
        cuts = sorted(set(t for gate in GATES_US for t in gate) | set(times[:-1]))
        areas = {}
        for lo, hi in zip(cuts, cuts[1:]):
            h = (hi-lo)*1e-6
            a, b = np.array([np.interp([lo, hi], times, drive) for drive in ACC]).T/10
            state[-4:-2], state[-2:] = a, (b-a)/h
            state = expm(h*gen) @ state
            areas[hi] = state[-5]
        expected = [(areas[b]-areas[a])*1e6/(b-a) for a, b in GATES_US]
        np.testing.assert_allclose(study(2)["tetra_m"], expected, atol=1e-16, rtol=1e-9)
