import unittest

from benchmarks.axial_windows import study, profile_request
from benchmarks.shoe_free_bath import rise_bounds


class PairedWindows(unittest.TestCase):
    def test_geometry_and_width(self):
        reference = 4e-7*rise_bounds(2.5, 12)[0]
        for divisions, width, decision in [(1, .1, "unresolved"), (2, .1, "below"),
                                           (2, 1., "unresolved"), (3, 1., "below")]:
            row = study(divisions, width)["bounds"]
            lo, hi = row["free_travel_m"]
            self.assertLess(lo, reference)
            self.assertGreater(hi, reference)
            self.assertEqual(row["clearance_comparison"], decision)

    def test_broader_uncertainty(self):
        case = study()
        before = case["request"]["temperature_K"]
        after = profile_request(case["probes"], 2.5, .01, .2)["temperature_K"]
        for (a, b), (c, d) in zip(before, after):
            self.assertLess(c, a)
            self.assertGreater(d, b)
        with self.assertRaises(ValueError):
            profile_request(case["probes"], 2.49, .01, .1)

    def test_ramp_synthesis(self):
        a, b = (study(2, .4, segments=n)["bounds"] for n in (16, 32))
        self.assertAlmostEqual(a["free_travel_m"][1], b["free_travel_m"][1], delta=1e-10)
        with self.assertRaises(ValueError):
            study(segments=3)
