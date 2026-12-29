from unittest import TestCase

from benchmarks.shoe_volume import cooling, refined, uniform_slab
from os_physics import solve


class CoolingVolume(TestCase):
    def test_uniform_limit(self):
        exact = uniform_slab()
        coarse = cooling(16, 4, True)
        fine = cooling(32, 4, True)
        self.assertAlmostEqual(coarse, cooling(16, 9, True))
        self.assertLess(abs(fine-exact), .26*abs(coarse-exact))
        self.assertLess(cooling(32, 16), 1.44)
        self.assertGreater(fine, 1.96)

    def test_fixed_shoe_travel(self):
        data = refined(4)
        data["parts"]["bar"]["shape"][0] = 2
        data["thermal"]["times_s"] = [0, 1]
        fields = solve(data)["fields"]
        row = fields["intervals"][0]["stop_feedback"]
        self.assertAlmostEqual(row["conductance_W_K"], .3969, delta=.001)
        self.assertAlmostEqual(fields["intervals"][0]["stored_J"], -row["heat_J"])
