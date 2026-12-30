import unittest

import numpy as np

from benchmarks.fixture_pressure_replay import measure, redistribute, study


class PressureReplay(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.source = study("P1", trilinear=True, depth=0, include_temperature=True)
        cls.pulse = redistribute((10, 2, 1), 1.e-7)

    def test_recover_full(self):
        result = measure(self.source, self.pulse, 1, 0, (0., 3.e-6), 635.18, 1.02558e-6, (1, 2))
        traces = result["traces"]
        self.assertLessEqual(result["stopping"]["max_update_K"], 1.e-9)
        self.assertGreaterEqual(result["stopping"]["iterations"], 8)
        self.assertEqual(traces["full"], traces["mechanical_x1"])
        self.assertEqual(len(traces["mechanical_x2"]), 5)
        for key in ("tilt_nrad", "tilt_rate_nrad_s"):
            values = {k: np.array([r[key] for r in rows]) for k, rows in traces.items()}
            np.testing.assert_array_equal(values["replay_error"], 0.)
            np.testing.assert_allclose(values["full"], values["fixed"]+values["feedback"], atol=1.e-14)
        self.assertGreater(max(abs(r["tilt_nrad"]) for r in traces["feedback"]), 0.)
        self.assertLess(result["max_thermal_closure_K"], 1.e-14)

    def test_no_heat_change(self):
        result = measure(self.source, 0*self.pulse, 1, 0, (0., 3.e-6), 0., 0.)
        for row in result["window"].values():
            self.assertEqual(row["mean_nrad"], 0.)

    def test_control_envelopes(self):
        from benchmarks.fixture_pressure_replay import envelopes
        def row(value):
            return dict(traces=dict(fixed=[dict(time_s=t, tilt_nrad=value, tilt_rate_nrad_s=0.)
                                          for t in (0., 1., 2.)]))
        gate = (.1, .2, .5, 1.)
        report = dict(rows=[row(2.), row(1.)])
        self.assertEqual(envelopes(report, gate)["fixed"]["sign"], -1)
        self.assertIsNone(envelopes(report, gate, 1.)["fixed"]["sign"])
        with self.assertRaises(ValueError):
            envelopes(report, gate, -1.)
        self.assertEqual(envelopes(dict(unresolved="no path"), gate)["unresolved"], "no path")

    def test_affine_subdivisions(self):
        from benchmarks.fixture_pressure_replay import subdivide
        a, b, c = np.array([.02]), np.array([-.1]), np.array([.6])
        fields = list(subdivide(a, [b, c], 3))
        self.assertIs(fields[0], a)
        self.assertIs(fields[3], b)
        self.assertIs(fields[6], c)
        np.testing.assert_allclose(fields[1], [-.02])
        np.testing.assert_allclose(fields[4], [(.6-.2)/3])
        with self.assertRaises(ValueError):
            list(subdivide(a, [b, c], 0))
        with self.assertRaises(ValueError):
            measure(self.source, self.pulse, 1, 0, (0., 3e-6), 0., 0., (1, 1))
