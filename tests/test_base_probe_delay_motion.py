import unittest

import numpy as np

from benchmarks.base_probe_sweep import request
from os_physics.base_probes import _gate_motion, _mode_motion
from os_physics.project import run


class MotionBound(unittest.TestCase):
    def test_constant_step_and_memory(self):
        # Undamped step q=(1-cos(w*t))/w² has q''=cos(w*t).
        w = 100.
        gates = np.array([[0., 1.e-5], [.1, .2]])
        motion = _mode_motion(np.array([0., 1.]), np.ones((2, 1)), np.array([w*w]), np.zeros(1))
        unit = np.ones(1)
        bound = _gate_motion(motion, unit, gates, None, 0.)
        np.testing.assert_allclose(bound, [1., .2])
        tau = .01
        memory = _gate_motion(motion, unit*0, gates, tau, -2.)
        widths = np.diff(gates).ravel()
        np.testing.assert_allclose(memory, 2*(1-np.exp(-widths/tau))/(tau*widths))

    def test_translated_sweep_and_modal_tail(self):
        data = request()
        data["count"] = 6
        p = data["relative_probes"]["side"]
        p.update(delay_knots_s=[-50.e-6, 50.e-6], truncation_bound=True)

        def sweep():
            return run(data, "base_history")["relative_probes"]["side"]["candidates"][0]["sweep"]

        previous = sweep()["envelope"]
        p["delay_motion_bounds"] = True
        current = sweep()["envelope"]
        del data["count"]
        for key in ("delay_knots_s", "truncation_bound", "delay_motion_bounds"):
            del p[key]
        actual = np.asarray(sweep()["controls_m"])
        for key in ("retained", "all_modes"):
            a, b = [np.asarray(r[key]["endpoint_change_m"]) for r in (previous, current)]
            self.assertTrue(np.all(b[:, 0] >= a[:, 0]))
            self.assertTrue(np.all(b[:, 1] <= a[:, 1]))
            self.assertLess(np.diff(b).sum(), np.diff(a).sum())
        change = actual[-1, -1]-actual[0, 0]
        self.assertTrue(np.all(b[:, 0] <= change))
        self.assertTrue(np.all(change <= b[:, 1]))
        p["delay_motion_bounds"] = True
        with self.assertRaisesRegex(ValueError, "delay_motion_bounds"):
            sweep()
