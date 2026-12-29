from unittest import TestCase

from benchmarks.free_shoe import case, compare
from os_physics import solve


class FreeShoe(TestCase):
    def test_contact_and_time_errors(self):
        coarse = compare(4, 1, 0)
        fine = compare(4, 8, 3)
        self.assertLess(coarse["time_error_J"], -.25)
        self.assertAlmostEqual(fine["time_error_J"], -.040321, places=5)
        self.assertGreater(coarse["max_node_error_vs_implicit_K"], .1)
        self.assertLess(fine["max_node_error_vs_implicit_K"], .0006)
        self.assertLess(abs(fine["quadrature_error_J"]), .00011)
        self.assertGreater(fine["uniform_minus_local_J"], .10)

    def test_capacity_and_force(self):
        fields = solve(case(2, 2, 2))["fields"]
        self.assertAlmostEqual(sum(fields["capacity_J_K"]), 2.)
        for row in fields["intervals"]:
            self.assertAlmostEqual(row["stored_J"], -row["stop_feedback"]["heat_J"])
            self.assertAlmostEqual(row["stop_feedback"]["compression_N"]/5e12,
                                   1e-4*1e-5*.63**2/2, delta=1e-12)
