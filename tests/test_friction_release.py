import unittest
from benchmarks.friction_release import compare


class FrictionRelease(unittest.TestCase):
    def test_endpoint_error(self):
        for n in (2, 4, 8):
            release = compare("release", n)
            closure = compare("closure", n)
            self.assertAlmostEqual(release["error_J"], -4.5e-6/n, places=16)
            self.assertAlmostEqual(closure["error_J"], 6e-6/n, places=16)
            for row in (release, closure):
                self.assertAlmostEqual(row["slip_work_J"], row["input_J"], places=16)

    def test_crossing(self):
        self.assertGreater(compare("closure", 3)["error_J"], compare("closure", 2)["error_J"])
