import unittest
from benchmarks.elastic_orbit import compare


class ElasticOrbit(unittest.TestCase):
    def test_compliance(self):
        coarse, fine = map(compare, (8, 16))
        for row in (coarse, fine):
            self.assertLess(row["stiffness_residual_m"], 1e-15)
            self.assertLess(row["center_work_J"], row["polygon_J"])
            self.assertLess(row["polygon_J"], row["exact_circle_J"])
        self.assertLess(fine["max_update_error_m"], coarse["max_update_error_m"])
