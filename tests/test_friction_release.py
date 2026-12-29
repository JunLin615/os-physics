import unittest
from benchmarks.friction_release import compare, path
from os_physics import solve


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

    def test_linear(self):
        for mode in ("release", "closure"):
            for n in (2, 4):
                row = compare(mode, n, "linear")
                self.assertAlmostEqual(row["input_J"], row["exact_J"], places=16)
                self.assertAlmostEqual(row["error_J"], 0., places=16)

    def test_reversal(self):
        # Start on the positive cap, reverse 9 µm as the cap falls to
        # 1.5 N. Trial reaches the negative cap after 6/(9+1.5) of the step.
        model = path("release", 1, "linear")
        model["steps"][1]["support_m"] = [[.5e-6, -6e-6, 0.]]
        last = solve(model)["history"][-1]
        self.assertAlmostEqual(last["input_J"], 4.5e-6*(1.5+.75*3/7), places=16)

    def test_unsupported(self):
        with self.assertRaisesRegex(ValueError, "zero-gap"):
            compare("closure", 3, "linear")
        model = path("release", 1, "linear")
        model["steps"][1]["support_m"] = [[.5e-6, 3e-6, 3e-6]]
        with self.assertRaisesRegex(ValueError, "collinear"):
            solve(model)
