import unittest

from os_physics import examples


class Post(unittest.TestCase):
    def test_matched(self):
        comparison = examples.solve("workflow/post_mount")["steps"]["compare"]["fields"]
        direct, post = comparison["rows"]
        self.assertEqual(set(post["changes"]), {
            f"inputs/assembly/bodies/{name}/mesh/text" for name in ("hot", "cold")})
        for row, height in zip((direct, post), (.01, .03)):
            v = row["values"]
            self.assertAlmostEqual(v["mass_kg"], 2*2700*height*.01**2)
            self.assertGreater(v["optic_3s_K"], v["reference_3s_K"])
            self.assertLess(v["margin_rad"], 0)
            self.assertEqual(v["min_tension_N"], 0)
        self.assertGreater(post["delta"]["sampled_stress_Pa"], 0)
        self.assertLess(post["delta"]["all_gates_rad"], 0)
        self.assertGreater(post["delta"]["optic_10s_K"], 0)
