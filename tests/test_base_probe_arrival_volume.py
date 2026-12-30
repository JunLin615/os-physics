import unittest

import numpy as np
from scipy.linalg import expm

from benchmarks.base_probe_arrival import ACC, TAU, TICKS
from benchmarks.base_probe_arrival_mixed import GATES, YS, ZS
from benchmarks.base_probe_arrival_volume import operator, sensors, study


class Volume(unittest.TestCase):
    def test_quadratic_weak_form_and_direct_time_history(self):
        apply, mass, upper = operator(1, 2)
        # Assemble two 100 mm cubes directly at quadratic Lobatto points.
        d = 10*np.array([[-3, 4, -1], [-1, 0, 1], [1, -4, 3]])
        weights = np.array([1, 4, 1])/60
        w = np.kron(weights, np.kron(weights, weights))
        grad = []
        for i in range(3):
            a = [np.eye(3)]*3
            a[i] = d
            grad.append(np.kron(a[0], np.kron(a[1], a[2])))
        full = np.zeros((135, 135))
        diag = np.zeros(135)
        for offset in (0, 18):
            sel = (np.arange(27)+offset+45*np.arange(3)[:, None]).ravel()
            local = np.zeros((81, 81))
            div = np.hstack(grad)
            local += div.T @ (w[:, None]*div)
            for i in range(3):
                for j in range(3):
                    strain = np.zeros((27, 3, 27))
                    strain[:, i] += grad[j]/2
                    strain[:, j] += grad[i]/2
                    strain = strain.reshape(27, 81)
                    local += 2*strain.T @ (w[:, None]*strain)
            full[np.ix_(sel, sel)] += 640*local
            diag[sel] += np.tile(w, 3)
        free = np.arange(135) % 45 >= 9
        np.testing.assert_allclose(diag[free], np.tile(mass.ravel(), 3))
        k = full[np.ix_(free, free)]/diag[free, None]
        x = np.random.default_rng(94).normal(size=(3, *mass.shape))
        np.testing.assert_allclose(apply(x).ravel(), k @ x.ravel(), atol=1e-7)
        self.assertLess(np.linalg.eigvals(k).real.max(), upper**2)

        def shape(mm):
            s = mm/50-1
            return np.array([s*(s-1)/2, 1-s*s, s*(s+1)/2])

        read = np.zeros((4, 108))
        for i, y in enumerate(YS[1:]):
            delta = np.kron(shape(YS[0])-shape(y), shape(ZS[0])-shape(ZS[1]))
            for j in range(2):
                read[2*i+j, 27+36*j:36+36*j] = delta
        np.testing.assert_allclose(sensors(1, 2).reshape(2, 9), read[::2, 27:36])

        # Relative coordinates, lag, area, prescribed acceleration and jerk.
        gen = np.zeros((228, 228))
        gen[:108, 108:216] = np.eye(108)
        gen[108:216, :108] = -k
        gen[108:216, 224:226] = -np.repeat(np.eye(3)[:, :2], 36, axis=0)
        gen[216:220, :108] = read/TAU
        gen[216:220, 216:220] = -np.eye(4)/TAU
        gen[220:224, 216:220] = np.eye(4)
        gen[224:226, 226:] = np.eye(2)
        state = np.zeros(228)
        times = np.array(TICKS)*100
        cuts = sorted(set(t for gate in GATES for t in gate) | set(times[:-1]))
        areas = {}
        for lo, hi in zip(cuts, cuts[1:]):
            h = (hi-lo)*1e-6
            a, b = np.array([np.interp([lo, hi], times, drive) for drive in ACC]).T/10
            state[224:226], state[226:] = a, (b-a)/h
            state = expm(h*gen) @ state
            areas[hi] = state[220:224]
        expected = [(areas[b]-areas[a])*1e6/(b-a) for a, b in GATES]
        out = study(1, 2)
        np.testing.assert_allclose(out["contrast_m"], np.array(expected).reshape(3, 2, 2)
                                   .transpose(1, 0, 2), atol=1e-17, rtol=1e-8)

    def test_more_polynomial_nodes_and_guards(self):
        baseline = study(2, 3)
        more = study(2, 3, 16)
        self.assertLess(max(more["polynomial_error_m"]), min(baseline["polynomial_error_m"]))
        np.testing.assert_allclose(more["contrast_m"], baseline["contrast_m"], atol=1e-17)
        for args in ((1, 0), (-1, 2), (1, 2, -1)):
            with self.assertRaises(ValueError):
                study(*args)

    def test_centre_anchored_rectangles(self):
        from benchmarks.base_probe_arrival_mixed import onset
        from benchmarks.base_probe_arrival_plane import line
        from benchmarks.base_probe_arrival_volume import controls

        p = line(.1, 4, 4)[0]*1000
        weights = sensors(4, 4)
        masked = controls(weights, 4, 4)
        tip = np.random.default_rng(814).normal(size=(17, 17))
        for i, row in enumerate(weights):
            for j, (_, end) in enumerate(GATES):
                direct = sum(row[a, b]*(tip[a, b]-tip[a, 8]-tip[8, b]+tip[8, 8])
                             for a, y in enumerate(p) for b, z in enumerate(p)
                             if onset(y, z) > end*1e-6)
                self.assertAlmostEqual((masked[i, j]*tip).sum(), direct)
        for axis in (2, 3):
            np.testing.assert_allclose(masked.sum(axis=axis), 0., atol=2e-15)

    def test_axial_only_refinement_and_control_sum(self):
        out = study(2, 2, axial=7, split=True)
        self.assertEqual(out["cells"], [7, 2, 2])
        baseline = study(2, 2, axial=7)
        np.testing.assert_allclose(np.add(out["prearrival_m"], out["remainder_m"]),
                                   baseline["contrast_m"], atol=1e-18)
        with self.assertRaises(ValueError):
            study(1, 3, split=True)
        with self.assertRaises(ValueError):
            study(1, 2, axial=0)
