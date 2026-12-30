import unittest

import numpy as np

from benchmarks.base_probe_wave import echoes
from benchmarks.base_probe_wave_gates import SIXTH, study, survey
from benchmarks.base_probe_wave_space import axial


class Gates(unittest.TestCase):
    def test_schedule_replay_including_fourth_echo(self):
        for edge, common in ((13.32, False), (1275., True), (4000., True)):
            result = study(48, edge, 128, common)
            self.assertEqual(result["status"], "exceeded")
            self.assertEqual(result["offsets_us"][0], 0.)
            times = np.array(SIXTH.edges_ms)+np.array(result["offsets_us"])/1000
            self.assertTrue(np.all(np.diff(times) > 0))
            pulse = SIXTH._replace(edges_ms=tuple(times))
            expected = axial(48, pulse)[-1]-echoes(pulse)
            np.testing.assert_allclose(result["schedule_errors_m"], expected, atol=1e-16, rtol=0)
            self.assertGreater(max(abs(expected)), 1e-8)

    def test_no_claim_across_unresolved_counts(self):
        result = survey(54, 200., 128)
        self.assertIsNone(result["minimum_n"])
        self.assertEqual(result["first_within"]["n"], 54)
        self.assertIn(53, result["unresolved"])
        self.assertEqual(study(53, 200., 512)["status"], "within")
        for edge, common in ((250., False), (4001., True)):
            with self.assertRaises(ValueError):
                study(edge_us=edge, common=common)
