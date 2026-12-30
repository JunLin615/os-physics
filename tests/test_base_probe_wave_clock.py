import unittest

import numpy as np

from benchmarks.base_probe_wave import echoes
from benchmarks.base_probe_wave_clock import study
from benchmarks.base_probe_wave_space import axial
from benchmarks.base_probe_wave_transfer import SIXTH


class Clock(unittest.TestCase):
    def test_witnesses_against_dense_line_and_echoes(self):
        for n, edge, common in ((12, 0, False), (48, 13.32, False), (48, 1275, True)):
            record = study(n, edge, 128, common)
            self.assertEqual(record["status"], "exceeded")
            for row in record["rows"]:
                edges = list(SIXTH.edges_ms)
                edges[6] += row["opening_us"]/1000
                edges[7] += row["closing_us"]/1000
                pulse = SIXTH._replace(edges_ms=tuple(edges))
                expected = axial(n, pulse)[-1]-echoes(pulse)
                self.assertLess(abs(expected[6]-row["error_m"]), 1e-16)

    def test_endpoint_cells_and_continuous_radii(self):
        self.assertEqual(study(48, 13.31, 16)["status"], "unresolved")
        self.assertEqual(study(48, 13.31, 1024)["status"], "within")
        self.assertEqual(study(48, 1274, 4096, True)["status"], "within")
        for edge, common in ((750, False), (9000, True), (-1, True), (np.nan, False)):
            with self.assertRaises(ValueError):
                study(edge_us=edge, common=common)
