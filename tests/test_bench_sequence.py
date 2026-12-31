import unittest

from os_physics import bench, posts


class Sequence(unittest.TestCase):
    def test_order(self):
        cases = [posts.sequenced(pad) for pad in ("hot", "cold")]
        results = [bench.solve(**dict(c, cycles=3)) for c in cases]
        self.assertEqual(cases[0]["assembly"]["stages"][2:], cases[1]["assembly"]["stages"][2:])
        for i, r in enumerate(results):
            h = r["mount"]["result"]["history"]
            self.assertEqual(len(h), 3+3*18)
            self.assertEqual(h[1]["structure"]["ties"][2-i]["tension_N"], 0.)
            self.assertGreater(h[1]["structure"]["ties"][1+i]["tension_N"], .7)
            self.assertEqual([x["end_s"] for x in r["repetition"]["rows"]], [603, 1203, 1803])
            self.assertEqual(r["periodic"]["rows"][0]["gates"][0]["near"]["interval_s"], [243, 303])
            self.assertEqual(r["phases"]["cool"]["samples"][0]["time_s"], 1503)
        a, b = [r["samples"][2]["reading_rad"][0] for r in results]
        self.assertGreater(a-b, .7e-6)

    def test_bad_prefix(self):
        with self.assertRaisesRegex(ValueError, "seating_steps"):
            bench.solve(**dict(posts.sequenced(), seating_steps=0))
