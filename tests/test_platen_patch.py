import unittest

from benchmarks.platen_feedback import run


class Patch(unittest.TestCase):
    def test_shares(self):
        point = run(4, 4, 0.)["history"][-1]
        patch = run(4, 4, 0., width_m=.002)["history"][-1]
        self.assertAlmostEqual(patch["work_J"], .016)
        self.assertLess(abs(patch["defect_J"]), 1e-15)
        self.assertNotAlmostEqual(point["peak_plate_K"], patch["peak_plate_K"])
        centre = run(4, 4, 0., width_m=.002, order=1)["history"][-1]
        self.assertEqual(point, centre)
        with self.assertRaises(ValueError):
            run(4, 4, width_m=.0021)
