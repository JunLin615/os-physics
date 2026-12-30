import unittest

import numpy as np

from benchmarks.base_probes import request
from os_physics.project import run


class OmittedModes(unittest.TestCase):
    def test_gate_impulse(self):
        data = request()
        probe = data["relative_probes"]["side"]
        del probe["log"]
        probe.update(truncation_bound=True, windows_s=[[.002, .009], [0., .1]])
        def solve(count):
            fields = run(dict(data, count=count), "base_history")
            return fields["relative_probes"]["side"]["candidates"][0]

        reduced, full = solve(2), solve(3)
        self.assertEqual(full["truncation"], dict(omitted_count=0, bound_m=[0., 0.]))
        self.assertEqual(reduced["truncation"]["omitted_count"], 1)
        bound = reduced["truncation"]["bound_m"]
        np.testing.assert_allclose(bound, [(.0035+.002*12/13)/np.sqrt(12000.), .03/1200])
        self.assertTrue(np.all(np.abs(full["predicted_m"]) <= bound))
        self.assertGreater(abs(full["predicted_m"][0]), 1e-6)
        np.testing.assert_allclose(reduced["predicted_m"], 0., atol=1e-16)

    def test_damped_readout(self):
        data = request()
        data.update(mass_per_s=18., stiffness_s=.0002)
        probe = data["relative_probes"]["side"]
        probe.update(axis=[.6, 0., .8], truncation_bound=True,
                     readout=dict(tau_s=.004, initial_m=1e-5))
        def point(count):
            return run(dict(data, count=count), "base_history")["relative_probes"]["side"]["candidates"][0]
        a, b = point(2), point(3)
        for key in ("predicted_m", "unfiltered_m"):
            errors = np.abs(np.subtract(a[key], b[key]))
            self.assertTrue(np.all(errors <= a["truncation"]["bound_m"]))
        probe["truncation_bound"] = 1
        with self.assertRaises(ValueError):
            point(2)

    def test_multiple_cells(self):
        from benchmarks.base_probe_tail import study
        for point in study():
            self.assertEqual(point["count"]+point["truncation"]["omitted_count"], 24)
            for changes in point["relative_to_full"].values():
                self.assertTrue(np.all(np.abs(changes) <= point["truncation"]["bound_m"]))

    def test_missing_derivatives_and_window_changes(self):
        data = request()
        probe = data["relative_probes"]["side"]
        del probe["log"]
        windows = np.array([[.004, .011], [.011, .033], [0., .1]])
        shifts = np.array([[.0001, -.0001], [.0001, .0001], [.0001, -.0001]])
        probe.update(truncation_bound=True, window_bounds=True)

        def point(n, w):
            probe["windows_s"] = w.tolist()
            result = run(dict(data, count=n), "base_history")
            return result["relative_probes"]["side"]["candidates"][0]

        for filtered in (False, True):
            if filtered:
                probe["readout"] = dict(tau_s=.005, initial_m=40e-9)
            reduced, full = point(2, windows), point(3, windows)
            tail = reduced["truncation"]["window_bounds"]
            self.assertAlmostEqual(tail["speed_m_s"], .01)
            self.assertAlmostEqual(tail["acceleration_m_s2"], 2.)
            self.assertEqual(full["truncation"]["window_bounds"]["each_endpoint_m_s"], [0.]*3)
            gradients = [np.array(x["window_bounds"]["endpoint_derivatives_m_s"])
                         for x in (full, reduced)]
            edge = np.array(tail["each_endpoint_m_s"])
            self.assertTrue(np.all(abs(gradients[0]-gradients[1]) <= edge[:, None]))
            change = np.subtract(point(3, windows+shifts)["predicted_m"], full["predicted_m"])
            u, v = shifts.T
            acceleration = tail["acceleration_m_s2"]+reduced["window_bounds"]["acceleration_m_s2"]
            allowance = edge*(abs(u)+abs(v))+acceleration*(u*u+u*v+v*v)/6
            self.assertTrue(np.all(abs(change-(gradients[1]*shifts).sum(axis=1)) <= allowance))

    def test_missing_initial_acceleration(self):
        data = request()
        del data["acceleration_logs"]
        data["base_m_s2"] = [[0., 0., 1.], [0., 0., 1.]]
        probe = data["relative_probes"]["side"]
        probe.update(truncation_bound=True, window_bounds=True)
        result = run(dict(data, count=2), "base_history")
        tail = result["relative_probes"]["side"]["candidates"][0]["truncation"]["window_bounds"]
        self.assertAlmostEqual(tail["acceleration_m_s2"], 1.)
        self.assertAlmostEqual(tail["speed_m_s"], 1/np.sqrt(12000.))

    def test_missing_lag_and_window_interaction(self):
        data = request()
        probe = data["relative_probes"]["side"]
        del probe["log"]
        probe.update(truncation_bound=True, window_bounds=True)
        w = np.array([[0., .004], [.004, .011], [.011, .033]])
        shift = np.array([[0., .0001], [.0001, -.0001], [-.0001, -.0001]])
        tau, step = .005, .0005

        def point(n, t, windows, y=40e-9):
            probe.update(windows_s=windows.tolist(), readout=dict(
                tau_s=t, initial_m=y, lag_bounds=True))
            return run(dict(data, count=n), "base_history")["relative_probes"]["side"]["candidates"][0]

        reduced = point(2, tau, w)
        tail = reduced["truncation"]
        self.assertEqual(tail, point(2, tau, w, -1e-6)["truncation"])
        self.assertEqual(point(3, tau, w)["truncation"]["lag_bounds"]["first_m_s"], [0.]*3)
        samples = []
        for t in (tau-step, tau, tau+step):
            samples.append(np.subtract(point(3, t, w)["predicted_m"], point(2, t, w)["predicted_m"]))
        bounds = tail["lag_bounds"]
        self.assertTrue(np.all(abs(samples[2]-samples[0]) <= 2*step*np.array(bounds["first_m_s"])))
        second = abs(samples[2]+samples[0]-2*samples[1])
        self.assertTrue(np.all(second <= step**2*np.array(bounds["second_m_s2"])))

        def changes(t):
            return np.subtract(point(3, t, w+shift)["predicted_m"], point(3, t, w)["predicted_m"])

        mixed = abs(changes(tau-step)-changes(tau))
        acceleration = (reduced["window_bounds"]["raw_acceleration_m_s2"]
                        +tail["window_bounds"]["acceleration_m_s2"]+40e-9/(tau-step)**2)
        self.assertTrue(np.all(mixed <= acceleration*step*abs(shift).mean(axis=1)))

    def test_acceleration_energy_after_slope_reversal(self):
        from os_physics.base_probes import _tail_motion
        # Acceleration starts as sin(omega*t)/omega. Reverse the slope
        # at pi/omega. The jerk jumps from -1 to -3, so the following
        # quarter-cycle attains the acceleration bound exactly.
        omega = 1000.
        h = np.pi/omega
        times = np.array([0., h, 2*h])
        values = np.array([[0.], [h], [0.]])
        result = _tail_motion(np.array([[0., 2*h]]), times, values,
                              np.array([omega**2]), np.zeros(1), np.ones(1))
        self.assertAlmostEqual(result["acceleration_m_s2"], 3/omega)
        self.assertAlmostEqual(result["speed_m_s"], 4/omega**2)

    def test_affine_particular_with_initial_drive(self):
        from os_physics.base_probes import _tail_correction
        times = np.array([0., .01, .04])
        windows = np.array([[.002, .011], [.011, .037]])
        force = (1.+3*times)[:, None]
        for tau in (None, .005):
            result = _tail_correction(windows, times, force, np.array([40000.]),
                                      np.array([10.]), np.array([-2.]), tau)
            start = -2*(1.-30/40000)/40000
            slope = -6/40000
            expected = start+slope*windows.mean(axis=1)
            if tau:
                a, b = windows.T
                expected -= tau*slope+(start-tau*slope)*tau*(np.exp(-a/tau)-np.exp(-b/tau))/(b-a)
            np.testing.assert_allclose(result["correction_m"], expected, rtol=1e-12)

    def test_signed_correction_and_remainder(self):
        from benchmarks.base_critical import support
        data = request()
        data.update(structure=support(1)[0], mass_per_s=20., stiffness_s=.0001)
        probe = data["relative_probes"]["side"]
        del probe["log"]
        probe.update(point_m=[.2, .08, .06], tail_correction=True)

        def point(n):
            result = run(dict(data, count=n), "base_history")
            return result["relative_probes"]["side"]["candidates"][0]

        for filtered in (False, True):
            if filtered:
                probe["readout"] = dict(tau_s=.005, initial_m=1e-6)
            full = point(24)
            self.assertEqual(full["truncation"]["correction_m"], [0., 0.])
            for n in (2, 8, 16):
                partial = point(n)
                tail = partial["truncation"]
                observed = np.subtract(full["predicted_m"], partial["predicted_m"])
                self.assertTrue(np.all(abs(observed-tail["correction_m"]) <= tail["remainder_m"]))
        probe["tail_correction"] = 1
        with self.assertRaises(ValueError):
            point(2)
