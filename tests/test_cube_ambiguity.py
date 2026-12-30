import unittest

from benchmarks.cube_ambiguity import compare, survey
from benchmarks.cube_probe import heat, series, PROBE


class CubeAmbiguity(unittest.TestCase):
    def test_shared_reading(self):
        data = survey()
        candidates = data["candidates"]
        for row in candidates.values():
            self.assertLess(row["second_upper_K"], .005)
            self.assertGreater(row["first_lower_K"], .005)
            self.assertLess(row["ambiguity_lower_K"], row["ambiguity_upper_K"])
            for share in row["shares"]:
                q, _ = heat(share)
                for box, target in ((PROBE, .003958850306), (row["box_nm"], row["common_reading_K"])):
                    check = series(q, box, (80, 80, 40))
                    self.assertLess(abs(check["mean_K"]-target)+check["tail_K"], .0002)
        for key in ("first", "second"):
            self.assertLess(candidates[key]["ambiguity_upper_K"],
                            candidates["original"]["ambiguity_lower_K"])

    def test_witness_required(self):
        data = survey(32, 64, 0.)
        self.assertNotIn("shares", data["candidates"]["first"])
        data["base"]["runs"]["outer"][1]["point_m"] = [0., 0., 0.]
        self.assertIn("unresolved", compare(data["base"], PROBE, .0002))
        with self.assertRaises(ValueError):
            compare(data["base"], PROBE, -.0001)
