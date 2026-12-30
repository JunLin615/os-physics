import unittest

from benchmarks.stop_footprint import snapshot
from os_physics import solve


class Snapshot(unittest.TestCase):
    def test_axial(self):
        data = snapshot(1, 1, 0, 2, (0, 1), 4.375)
        self.assertEqual(len(data["tetrahedra"]), 12)
        row, = solve(data)["stop_resultants"]
        # Whole end in compression. Uniform extension is the reciprocal
        # field for the total force even with a nonuniform applied load.
        self.assertEqual(row["active_area_m2"], row["area_m2"])
        expected = (1.5e-9+.6*.5/3.5e8)/(1/5e8+.36/3.5e8)
        self.assertAlmostEqual(-row["normal_force_N"], expected, places=10)
        with self.assertRaisesRegex(ValueError, "outside"):
            snapshot(1, 1, 0, 2, (0, 1), 11.)
