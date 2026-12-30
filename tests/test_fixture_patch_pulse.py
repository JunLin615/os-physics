import unittest
from unittest.mock import patch

import numpy as np

from benchmarks.fixture_patch_pulse import cross, redistribute
from benchmarks.fixture_transfer import SIZE, mesh


class PatchPulse(unittest.TestCase):
    def test_registered_energy_and_moments(self):
        for counts in ([10, 2, 1], [30, 6, 2]):
            q = redistribute(counts, 1.e-7)
            xyz = np.array(mesh(counts, SIZE, "bench")["nodes_m"])
            self.assertAlmostEqual(q.sum(), 0., delta=1.e-22)
            np.testing.assert_allclose(q @ xyz, [2.e-10, 0., 0.], rtol=0., atol=1.e-23)
            self.assertTrue((q[xyz[:, 2] > 0.] == 0.).all())
            self.assertTrue((q[xyz[:, 1] > .004] == 0.).all())
            np.testing.assert_array_equal(-q, redistribute(counts, -1.e-7))
        np.testing.assert_allclose(redistribute([10, 2, 1], 6.)[[8, 9, 10, 19, 20, 21]],
                                   [-2., 1., 1., -1., -1., 2.])
        with self.assertRaises(ValueError):
            redistribute([10, 3, 1], 1.)

    @patch("benchmarks.fixture_patch_pulse.study")
    @patch("benchmarks.fixture_patch_pulse.compare")
    def test_common_endpoints_and_failed_path(self, compare, study):
        study.side_effect = lambda _, plane, *a, **kw: dict(plane=plane)
        def solve(run, pulse, steps, duration, pulse_steps, **kw):
            rows = []
            for i in range(1, steps+1):
                v = i*run["plane"]
                rows.append(dict(reaction_change_N=v, tilt_change_nrad=-v, station_change_K=[v],
                                 fixed_path_K=[v], pressure_feedback_K=[0.]))
            return dict(history=rows, pulse_steps=pulse_steps)
        compare.side_effect = solve
        a, b = cross("thermal_plane", substeps=2)["interaction"]
        self.assertEqual(a["station_change_K"], [2])
        self.assertEqual(b["tilt_change_nrad"], -4)
        study.side_effect = [dict(plane=1), dict(unresolved="failed restart")]
        failed = cross("thermal_plane")
        self.assertNotIn("interaction", failed)
        self.assertEqual(failed["rows"]["space"]["unresolved"], "failed restart")
