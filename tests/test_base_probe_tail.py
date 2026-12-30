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
