import unittest

from benchmarks.feedback_solid_moving_mesh import search, restart


class MovingMesh(unittest.TestCase):
    def test_material_midpoint(self):
        source = search(4, 2, 3, 3.4777366, (7.,))
        same, = restart(source, 4, 2)["trials"]
        self.assertLess(abs(same["delta_K"]), 1e-8)
        self.assertLess(abs(same["delta_z_m"]), 1e-14)
        with self.assertRaises(ValueError):
            restart(dict(source, candidates=[]), 6, 4)

    def test_bounded_and_reassembled(self):
        source = search(4, 2, 3, 3.4777366, (13., 13.8))
        row = restart(source, 6, 4, bounded=True)
        self.assertEqual(len(row["candidates"]), 2)
        for trial, peak in zip(row["trials"], (310.056209, 310.879727)):
            self.assertAlmostEqual(trial["midpoint_K"], peak, delta=1e-5)
            self.assertLess(trial["residual_W"], 1e-9)
            self.assertLess(trial["assembly_error_K"], 1e-7)
            self.assertLess(trial["assembly_error_m"], 1e-12)
