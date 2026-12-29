import json
import unittest

from benchmarks.volume_compare import SAVED, compare


class VolumeCompare(unittest.TestCase):
    def setUp(self):
        self.source, *self.grids = map(json.loads, SAVED.read_text().splitlines())

    def test_depth_moment_and_temperature(self):
        self.assertEqual(len(self.grids), 4)
        for packet, bias in zip(self.grids, (.3030289547, 0., .03366988385, 0.)):
            row = compare(self.source, packet)
            self.assertAlmostEqual(row["moment_W_m"]/1e-16, 6.54231545, places=8)
            self.assertAlmostEqual(row["cart_minus_tet_K"], bias, places=9)
            for path in ("cartesian", "tetrahedral"):
                metric = row[path]
                self.assertAlmostEqual(metric["power_W"]/1e-8, 3.877215634, places=8)
                self.assertAlmostEqual(metric["sink_W"]/metric["power_W"], 1., places=9)
                self.assertLess(abs(metric["discrete_residual_K"]), 1e-9)
            tet = row["tetrahedral"]
            self.assertLess(abs(tet["bias_K"]), 1e-9)
            self.assertGreater(tet["max_top_error_K"], .05)

    def test_wrong_source_despite_same_total(self):
        self.grids[1]["result"]["source_power_W"].reverse()
        with self.assertRaisesRegex(ValueError, "source"):
            compare(self.source, self.grids[1])

    def test_partial_coverage_and_bad_transfer(self):
        self.grids[0]["result"]["status"] = "incomplete"
        with self.assertRaisesRegex(ValueError, "covered"):
            compare(self.source, self.grids[0])
        self.grids[2]["result"]["transfer"][0][0][1] *= .5
        with self.assertRaisesRegex(ValueError, "weights"):
            compare(self.source, self.grids[2])
