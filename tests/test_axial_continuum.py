import unittest

import numpy as np
from scipy.integrate import quad

from benchmarks.axial_continuum import surface, trial
from benchmarks.axial_three_flux import study


class Continuum(unittest.TestCase):
    def test_flux_jumps_and_reversal(self):
        left = np.array([[3., 0., 2.], [-2., 1., 0.], [-1., 1., 0.]])*1e4
        right = np.array([[0., 0., 1.], [-1., -1., 0.], [2., 0., 0.]])*1e4
        dt = 3.
        tip, error = surface(left, right, dt)
        # Substitute sqrt(age) and integrate each segment directly.
        for i in range(3):
            for s in (.12, .5, .81, 1.):
                t = (i+s)*dt
                for k in range(3):
                    def source(x, j):
                        u = (t-x*x)/dt-j
                        q = left[j, k]*(1-u)+right[j, k]*u
                        return q*(1+2*sum(np.exp(-40*n*n/x**2) for n in range(1, 6)))
                    val = 2/np.sqrt(np.pi*1e7)*sum(
                        quad(source, np.sqrt(max(0., t-(j+1)*dt)), np.sqrt(t-j*dt), args=(j,))[0]
                        for j in range(i+1))
                    approx = (1-s)*tip[i, k]+s*tip[i+1, k]
                    if s == 1.:
                        self.assertAlmostEqual(approx, val, delta=2e-12)
                    self.assertLessEqual(abs(approx-val), error[i, k]+2e-12)

    def test_mechanical_replay(self):
        r = trial(16, .01)
        row = study(16, post=True, bath_K=.01)["snapshots"][2]
        np.testing.assert_array_equal(r["force"][112], row["compression_N"])
        expansion = 400*((300+r["mean"][112, 2])*np.exp(2e-7*r["force"][112, 2])-300)
        self.assertAlmostEqual(expansion-2000, row["right_free_nm"], delta=5e-11)
        self.assertGreater(r["tip_error"][96, 0]+r["face_error"][96, 0], 1.)
        with self.assertRaises(ValueError):
            surface(np.ones((4, 3)), np.ones((4, 3)), 3.)

    def test_continuum_prefix(self):
        from benchmarks.axial_continuum_bound import study as bound
        row = bound(64)
        self.assertEqual(row["checked_s"], 6.)
        last = row["snapshots"][-1]
        self.assertGreater(last["right_slack_lower_nm"], 57.)
        self.assertLess(last["radius_N"], .01)
        with self.assertRaises(ValueError):
            bound(64, -.1)

    def test_matched_jump(self):
        from benchmarks.axial_continuum_bound import defects
        from benchmarks.axial_three_flux import unit
        t = np.array([.8, .81])
        np.testing.assert_allclose(unit(t, bi=17.048), unit(t, .9, 17.048),
                                   atol=1e-12, rtol=0)
        a = trial(32, .01)
        b = trial(32, .01, True)
        i = 6*32
        np.testing.assert_array_equal(a["force"][:i+1], b["force"][:i+1])
        # Full flux jump is h exp(-beta F) times the physical bath jump.
        for row in (a, b):
            jump = row["left"][i]-row["right"][i-1]
            total = jump+(4000+row["extra"])*row["switched"][i]
            force = row["force"][i]
            expected = (4000+100*force)*np.exp(-2e-7*force)*row["switched"][i]
            np.testing.assert_allclose(total, expected, atol=1e-5, rtol=0)
        self.assertLess(defects(b)[3][i], defects(a)[3][i]/5)

    def test_continuum_crossings(self):
        from benchmarks.axial_continuum_bound import append_run, study as bound, unique
        coarse = bound(64)
        self.assertFalse(coarse["unique_entry"])
        case = bound(128, limit=.05, match=True)
        self.assertTrue(case["unique_entry"])
        before, near, after = case["right_trace"]
        self.assertEqual([r["state"] for r in (before, near, after)],
                         ["open", "uncertain", "loaded"])
        self.assertLess(near["start_s"], 7.)
        self.assertGreater(near["end_s"], 7.)
        self.assertGreater(near["entry_lower_nm_s"], 200.)
        # A single unresolved or grazing step defeats the claim.
        for speed in (None, 0., -1.):
            trace = [before]
            append_run(trace, "uncertain", 300., 1, 1)
            append_run(trace, "uncertain", speed, 2, 1)
            append_run(trace, "uncertain", 300., 3, 1)
            self.assertFalse(unique(trace+[after]))

    def test_correlated_geometry(self):
        from benchmarks.axial_continuum_bound import defects, vertices, study as bound
        centre = trial(32, .01, True, 4.)
        corners = vertices(centre, 32, True, .01, 4., .0001, 400., .002)
        self.assertEqual(len(corners), 4)
        np.testing.assert_allclose([v["gap_nm"] for v in corners], [3.958, 3.962, 4.038, 4.042])
        np.testing.assert_allclose(np.mean([v["mean"] for v in corners], axis=0),
                                   centre["mean"], atol=1e-13)
        ds = [defects(v) for v in corners]
        ref = defects(centre)
        for j in (0, 3):
            self.assertTrue(np.all(ref[j] <= np.maximum.reduce([d[j] for d in ds])+1e-8))
        for setting in (dict(gap_nm=-1), dict(independent_nm=-.1),
                        dict(band_K=.001, slope_nm_K=400.), dict(band_K=.02)):
            with self.assertRaises(ValueError):
                bound(32, **setting)
        related = bound(64, gap_nm=4, band_K=.0001, slope_nm_K=400., match=True)
        box = bound(64, gap_nm=4, band_K=.0001, independent_nm=.04, match=True)
        self.assertLess(related["snapshots"][0]["radius_N"], box["snapshots"][0]["radius_N"])

    def test_impulse_prefix(self):
        from benchmarks.axial_continuum_bound import increment, study as bound
        f = np.array([[0., 2., 0.], [2., 0., 0.]])
        np.testing.assert_array_equal(increment(f, np.array([1., 1., 0.])),
                                      [[.25, 2.], [.25, 2.], [0., 0.]])
        fixed = bound(32, match=True, limit=.05)
        local = bound(32, match=True, limit=.05, adaptive=True)
        self.assertGreater(local["retries"], 0)
        self.assertLessEqual(local["largest_tube_K"], .05)
        self.assertLess(fixed["checked_s"], local["checked_s"])
        self.assertLess(local["checked_s"], 10.)
        last = local["snapshots"][-1]
        self.assertLess(last["error_K"], fixed["snapshots"][-1]["error_K"])
        pulse = np.array(local["checked_impulse_N_s"])
        self.assertTrue(np.all(pulse >= last["impulse_N_s"]))
        self.assertTrue(np.all(pulse[:, 1] >= pulse[:, 0]))
        self.assertEqual(pulse[2, 1], 0.)
