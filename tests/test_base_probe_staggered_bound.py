from fractions import Fraction as Q
import unittest

import numpy as np

from scipy.linalg import solve_continuous_lyapunov

from benchmarks.base_probe_anisotropy import directional
from benchmarks.base_probe_continuum_residual import exposures, midpoint
from benchmarks.base_probe_exact_residual import lag_gain_squared, lag_radius, work
from benchmarks.base_probe_fan import fan
from benchmarks.base_probe_ritz_integrals import analytic
from benchmarks.base_probe_weighted import compare, gain as weighted_gain
from benchmarks.base_probe_staggered import INITIAL, TAU, WINDOWS, memory
from benchmarks.base_probe_staggered_bound import Window, drive, study


class Continuum(unittest.TestCase):
    def test_traction_and_reinforcement(self):
        _, rays, c = fan(3, scale=1, component="y")
        self.assertEqual(sum(c), 0)
        self.assertEqual(sum(v[0]*a for v, a in zip(rays, c)), 1)
        self.assertEqual(sum(v[1]*a for v, a in zip(rays, c)), 0)
        # Unit zz strain throughout the volume. Isotropic inverse majorant.
        field = [{}, {}, {(0, 0, 1, 0): Q(1, 20)}]
        stress = [480000, 480000, 1440480]
        expected = Q(5*sum(x*x for x in stress)-sum(stress)**2, 5*960000*500)
        self.assertEqual(work([{}, {}, {}], field, Q(1), extra_z_Pa=480), expected)
        with self.assertRaises(ValueError):
            work([{}, {}, {}], field, Q(1), extra_z_Pa=-1)

    def test_constant_residual_ramps_up_before_full_coverage(self):
        body = [{}, {(0, 0, 0, 0): Q(1)}, {}]
        elastic = [{}, {}, {(0, 0, 1, 0): Q(1, 20)}]
        h = Q(1, 1000)
        base = work(body, elastic, h, extra_z_Pa=480)
        record = Window(2, [Q(1)])
        # Integral of min(t/2h,1)^2 over successive intervals, in units h.
        for ratio in (Q(1, 12), Q(2, 3), Q(5, 3)):
            record.push(body, elastic, h, None)
            self.assertEqual(record.energy, ratio*base)

    def test_impulse_norm_against_gramian(self):
        for x in (100, 10000, 101931, 1000000, 10**9):
            w = np.sqrt(x)
            a = np.array([[0., w, 0.], [-w, -20-.0001*x, 0.], [200., 0., -200.]])
            gram = solve_continuous_lyapunov(a, np.diag([0., -x, 0.]))
            gain = lag_gain_squared(Q(x, 200000))
            self.assertAlmostEqual(gram[2, 2], float(gain), places=9)
            self.assertLess(gain, 526)
            for rate in (0, 5, 40, 100, 400):
                tilted = solve_continuous_lyapunov(a-rate*np.eye(3), np.diag([0., -x, 0.]))
                self.assertLess(tilted[2, 2], weighted_gain(rate))
        self.assertGreater(lag_gain_squared(Q(1, 2)), 525)
        self.assertEqual(lag_radius(Q(1, 526), Q(4)), 2)
        with self.assertRaises(ValueError):
            lag_gain_squared(0)

    def test_shift_weights_old_steps_more(self):
        h = Q(1, 1000)
        early = compare([Q(1)], [Q(1), Q(0)], h)
        late = compare([Q(1)], [Q(0), Q(1)], h)
        for a, b in zip(early, late):
            rate = a["rate_per_s"]
            self.assertAlmostEqual(float(Q(a["weighted_work_J_s"])), np.exp(.004*rate))
            self.assertAlmostEqual(float(Q(b["weighted_work_J_s"])), np.exp(.002*rate))
        with self.assertRaises(ValueError):
            compare([Q(1)], [Q(-1)], h)
        with self.assertRaises(ValueError):
            weighted_gain(-1)

    def test_trial_against_exponential(self):
        self.assertEqual(drive(Q(5, 1000)), (0, Q(-4, 5)))
        report = study(average=True)
        mass, stiffness, load, read = analytic(2)
        stiffness += 480*directional(2, 90.)
        acc = np.array([drive(Q(i, 1000)) for i in range(34)], float).T
        u, v = midpoint(np.asarray(mass, float), np.asarray(stiffness, float),
                        np.asarray(load[:, 1:], float), acc, 20., .0001, .001)
        trial = memory(WINDOWS, INITIAL, TAU)
        for j, axis in enumerate((read.reshape(3, -1)[[0, 2, 1]].ravel(), read)):
            trial[:, j] += exposures(.001, TAU, WINDOWS, axis @ u[:, :-1], axis @ v[:, :-1],
                                     axis @ np.diff(v)/.001)
        for row, value in zip(report["rows"], trial, strict=True):
            np.testing.assert_allclose(row["approximate_trial_m"], value, rtol=0., atol=1e-14)
            winners = [case for case in row["weighted"]
                       if case["rate_per_s"] == row["selected_rate_per_s"]]
            self.assertEqual(len(winners), 1)
            for h, radius, prior in zip(report["compliance_m_N"], row["impulse_radius_m"],
                                        row["averaged_radius_m"]):
                self.assertLess(Q(radius), Q(prior))
                self.assertGreaterEqual(Q(radius)**2, 526*Q(h)*Q(row["averaged_work_J_s"]))
            for lo, hi, x, y in zip(row["lower_m"], row["upper_m"],
                                    row["best_lower_m"], row["best_upper_m"]):
                self.assertLess(Q(lo), Q(x))
                self.assertLess(Q(x), Q(y))
                self.assertLess(Q(y), Q(hi))
                self.assertLess(Q(lo), 0)
                self.assertGreater(Q(hi), 0)
